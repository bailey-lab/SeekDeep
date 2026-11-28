//
// SeekDeep - A library for analyzing amplicon sequence data
// Copyright (C) 2012-2026 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
// Jeffrey Bailey <Jeffrey.Bailey@umassmed.edu>
//
// This file is part of SeekDeep.
//
// SeekDeep is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// SeekDeep is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with SeekDeep.  If not, see <http://www.gnu.org/licenses/>.
//
#include "PmoProject.hpp"
#include <njhseq/objects/BioDataObject/pmo.h>

namespace njhseq {

namespace {
//the width needed so names made from positions sort in order
std::string paddedPos(size_t pos, size_t total) {
	auto ret = estd::to_string(pos);
	auto width = estd::to_string(total > 0 ? total - 1 : 0).size();
	return std::string(width > ret.size() ? width - ret.size() : 0, '0') + ret;
}
}  // namespace

std::string PmoProject::countName(Count count) {
	return Count::umis == count ? "umis" : "reads";
}

bool PmoProject::hasUmis(const pmo::PortableMicrohaplotypeObject & pmoObj) {
	bool any = false;
	for (const auto & run : pmoObj.detected_microhaplotypes_) {
		for (const auto & sampleResults : run.library_samples_) {
			for (const auto & targetResults : sampleResults.target_results_) {
				for (const auto & mhap : targetResults.mhaps_) {
					//NA is read as the max
					if (!mhap.umis_.has_value() || std::numeric_limits<uint32_t>::max() == mhap.umis_.value()) {
						return false;
					}
					any = true;
				}
			}
		}
	}
	return any;
}

bool PmoProject::hasUmis() const {
	return hasUmis_;
}

PmoProject::Count PmoProject::count() const {
	return count_;
}

std::string PmoProject::countName() const {
	return countName(count_);
}

PmoProject::PmoProject(const bfs::path & pmoFnp) :
		PmoProject(pmo::readPmo(pmoFnp), Count::reads) {
}

PmoProject::PmoProject(const pmo::PortableMicrohaplotypeObject & pmoObj, Count count) :
		count_(count), hasUmis_(hasUmis(pmoObj)) {
	if (Count::umis == count_ && !hasUmis_) {
		throw std::runtime_error(njh::pasteAsStr(__PRETTY_FUNCTION__, ", error, can't use UMIs, not every detected haplotype has them"));
	}
	header_ = njh::json::parse(pmoObj.pmo_header_.to_json().dump());

	for (const auto & library : pmoObj.library_sample_info_) {
		librarySamples_.emplace_back(library.library_sample_name_);
		const auto & specimen = pmoObj.specimen_info_.at(library.specimen_id_);
		specimenNames_[library.library_sample_name_] = specimen.specimen_name_;
		auto specimenJson = specimen.to_json();
		for (const auto & field : specimenJson.items()) {
			if ("specimen_name" != field.key() && field.value().is_primitive() && !field.value().is_null()) {
				auto value = field.value().is_string() ? field.value().get<std::string>() : field.value().dump();
				//values become part of the sub group urls
				for (auto & letter : value) {
					if ('/' == letter || '\\' == letter || '#' == letter || '?' == letter || '%' == letter) {
						letter = '-';
					}
				}
				meta_[library.library_sample_name_][field.key()] = value;
			}
		}
	}
	njh::sort(librarySamples_);

	//meta fields that split samples up, leaving out fields with one value or a different value for every sample
	std::map<std::string, std::set<std::string>> levels;
	for (const auto & sampleMeta : meta_) {
		for (const auto & field : sampleMeta.second) {
			levels[field.first].emplace(field.second);
		}
	}
	for (const auto & level : levels) {
		std::set<std::string> values = level.second;
		for (const auto & sample : librarySamples_) {
			values.emplace(metaValue(sample, level.first));
		}
		if (values.size() > 1 && values.size() < librarySamples_.size()) {
			metaGroups_.emplace_back(level.first);
		}
	}

	//a target can be in representative_microhaplotypes several times and mhap_id is the position within that entry
	std::vector<std::string> targetNameByMhapsId;
	std::vector<std::vector<uint32_t>> hapIdsByMhapsId;
	std::map<std::string, std::unordered_map<std::string, uint32_t>> hapIdBySeq;
	for (const auto & representatives : pmoObj.representative_microhaplotypes_.targets_) {
		const auto & info = pmoObj.target_info_.at(representatives.target_id_);
		targetNameByMhapsId.emplace_back(info.target_name_);
		hapIdsByMhapsId.emplace_back();
		auto & target = targets_[info.target_name_];
		target.name_ = info.target_name_;
		target.forwardPrimer_ = info.forward_primer_.seq_;
		target.reversePrimer_ = info.reverse_primer_.seq_;
		target.geneName_ = info.gene_name_.value_or("");
		hasTargetGeneNames_ = hasTargetGeneNames_ || !target.geneName_.empty();
		target.fakePrimers_ = info.target_attributes_.has_value() && njh::in(std::string(pmo::PMO_FAKE_PRIMERS_ATTRIBUTE), info.target_attributes_.value());
		auto & targetHapIds = hapIdBySeq[info.target_name_];
		for (const auto & mhap : representatives.microhaplotypes_) {
			auto search = targetHapIds.find(mhap.seq_);
			if (targetHapIds.end() == search) {
				search = targetHapIds.emplace(mhap.seq_, target.hapSeqs_.size()).first;
				target.hapSeqs_.emplace_back(mhap.seq_);
				target.hapNames_.emplace_back(mhap.microhaplotype_name_.has_value() ? mhap.microhaplotype_name_.value() : "");
				auto & aminoAcids = target.hapAminoAcids_.emplace_back();
				if (mhap.associated_protein_variants_.has_value()) {
					for (const auto & variant : mhap.associated_protein_variants_.value()) {
						const auto & loc = variant.protein_location_;
						aminoAcids.emplace_back(AminoAcidCall{loc.chrom_, variant.gene_name_.value_or(""), variant.alternative_gene_name_.value_or(""), loc.start_,
								loc.ref_seq_.value_or(""), loc.alt_seq_.value_or("")});
						hasGeneNames_ = hasGeneNames_ || variant.alternative_gene_name_.has_value();
					}
				}
				hasAminoAcidCalls_ = hasAminoAcidCalls_ || !aminoAcids.empty();
			}
			hapIdsByMhapsId.back().emplace_back(search->second);
		}
	}
	for (auto & target : targets_) {
		for (const auto hapPos : iter::range(target.second.hapNames_.size())) {
			if (target.second.hapNames_[hapPos].empty()) {
				target.second.hapNames_[hapPos] = target.first + "." + paddedPos(hapPos, target.second.hapNames_.size());
			}
		}
	}

	std::map<std::string, uint32_t> repeatedResults;
	for (const auto & run : pmoObj.detected_microhaplotypes_) {
		for (const auto & sampleResults : run.library_samples_) {
			const auto & sample = pmoObj.library_sample_info_.at(sampleResults.library_sample_id_).library_sample_name_;
			for (const auto & targetResults : sampleResults.target_results_) {
				auto & target = targets_.at(targetNameByMhapsId.at(targetResults.mhaps_target_id_));
				if (njh::in(sample, target.detected_)) {
					++repeatedResults[sample];
					continue;
				}
				//reads then UMIs
				std::map<uint32_t, std::pair<uint32_t, uint32_t>> countsByHapId;
				for (const auto & mhap : targetResults.mhaps_) {
					auto & counts = countsByHapId[hapIdsByMhapsId.at(targetResults.mhaps_target_id_).at(mhap.mhap_id_)];
					counts.first += mhap.reads_;
					if (hasUmis_) {
						counts.second += mhap.umis_.value();
					}
				}
				auto & detected = target.detected_[sample];
				for (const auto & hapCounts : countsByHapId) {
					detected.emplace_back(DetectedHap{hapCounts.first, Count::umis == count_ ? hapCounts.second.second : hapCounts.second.first,
							hapCounts.second.first, hapCounts.second.second});
				}
				//most of the count first, then most reads
				std::stable_sort(detected.begin(), detected.end(), [](const DetectedHap & first, const DetectedHap & second) {
					if (first.count_ != second.count_) {
						return first.count_ > second.count_;
					}
					return first.reads_ > second.reads_;
				});
			}
		}
	}
	for (const auto & repeated : repeatedResults) {
		std::cerr << __PRETTY_FUNCTION__ << ", warning, " << repeated.first << " has more than one set of results for " << repeated.second << " targets, only using the first of each" << std::endl;
	}
}

VecStr PmoProject::targetNames() const {
	return njh::getVecOfMapKeys(targets_);
}

bool PmoProject::hasTarget(const std::string & target) const {
	return njh::in(target, targets_);
}

VecStr PmoProject::sampleNames(const std::string & target) const {
	return njh::getVecOfMapKeys(targets_.at(target).detected_);
}

bool PmoProject::hasSample(const std::string & target, const std::string & sample) const {
	return hasTarget(target) && njh::in(sample, targets_.at(target).detected_);
}

std::string PmoProject::metaValue(const std::string & sample, const std::string & group) const {
	auto sampleMeta = meta_.find(sample);
	if (meta_.end() != sampleMeta) {
		auto value = sampleMeta->second.find(group);
		if (sampleMeta->second.end() != value) {
			return value->second;
		}
	}
	return "NA";
}

VecStr PmoProject::groupNames(const std::string & target) const {
	VecStr ret;
	for (const auto & group : metaGroups_) {
		if (subGroupNames(target, group).size() > 1) {
			ret.emplace_back(group);
		}
	}
	return ret;
}

bool PmoProject::hasGroup(const std::string & target, const std::string & group) const {
	return hasTarget(target) && njh::in(group, metaGroups_);
}

VecStr PmoProject::subGroupNames(const std::string & target, const std::string & group) const {
	std::set<std::string> ret;
	for (const auto & sample : targets_.at(target).detected_) {
		ret.emplace(metaValue(sample.first, group));
	}
	return VecStr(ret.begin(), ret.end());
}

bool PmoProject::hasSubGroup(const std::string & target, const std::string & group, const std::string & subGroup) const {
	return hasGroup(target, group) && njh::in(subGroup, subGroupNames(target, group));
}

VecStr PmoProject::subGroupSampleNames(const std::string & target, const std::string & group, const std::string & subGroup) const {
	VecStr ret;
	for (const auto & sample : targets_.at(target).detected_) {
		if (subGroup == metaValue(sample.first, group)) {
			ret.emplace_back(sample.first);
		}
	}
	return ret;
}

PmoProject::TargetTables PmoProject::genTables(const Target & target, const VecStr & samples) const {
	struct HapStats {
		double sumOfFracs_{0};
		uint64_t reads_{0};
		uint64_t umis_{0};
		VecStr samples_;
		VecStr clusterNames_;
	};
	struct SampleTotals {
		uint64_t count_{0};
		uint64_t reads_{0};
		uint64_t umis_{0};
	};
	const auto frac = [](uint64_t part, uint64_t total) {
		return 0 == total ? 0.0 : part / static_cast<double>(total);
	};
	//the fraction of each haplotype in each sample
	std::map<uint32_t, HapStats> hapStats;
	std::map<std::string, SampleTotals> sampleTotals;
	uint64_t totalReads = 0;
	uint64_t totalUmis = 0;
	uint64_t totalClusters = 0;
	for (const auto & sample : samples) {
		const auto & detected = target.detected_.at(sample);
		auto & totals = sampleTotals[sample];
		for (const auto & hap : detected) {
			totals.count_ += hap.count_;
			totals.reads_ += hap.reads_;
			totals.umis_ += hap.umis_;
		}
		totalReads += totals.reads_;
		totalUmis += totals.umis_;
		totalClusters += detected.size();
		for (const auto clusPos : iter::range(detected.size())) {
			auto & stats = hapStats[detected[clusPos].hapId_];
			stats.sumOfFracs_ += frac(detected[clusPos].count_, totals.count_);
			stats.reads_ += detected[clusPos].reads_;
			stats.umis_ += detected[clusPos].umis_;
			stats.samples_.emplace_back(sample);
			stats.clusterNames_.emplace_back(sample + "." + estd::to_string(clusPos));
		}
	}
	const double sampleCnt = samples.size();
	auto popInfoCols = [this, &target, &hapStats, &samples, &sampleCnt, &totalReads, &totalUmis, &frac](uint32_t hapId) {
		const auto & stats = hapStats.at(hapId);
		const double hapSampleCnt = stats.samples_.size();
		auto ret = toVecStr(target.hapNames_.at(hapId), samples.size(), "", stats.sumOfFracs_ / sampleCnt, stats.sumOfFracs_,
				stats.sumOfFracs_ / hapSampleCnt, frac(stats.reads_, totalReads),
				stats.samples_.size(), hapSampleCnt / sampleCnt, stats.reads_);
		if (hasUmis_) {
			addOtherVec(ret, toVecStr(frac(stats.umis_, totalUmis), stats.umis_));
		}
		addOtherVec(ret, toVecStr(stats.samples_.size(), target.hapSeqs_.at(hapId)));
		return ret;
	};
	//umi columns go after their read columns
	const auto withUmiCols = [this](VecStr cols, const std::string & after, const VecStr & umiCols) {
		if (hasUmis_) {
			auto pos = std::find(cols.begin(), cols.end(), after);
			cols.insert(pos + 1, umiCols.begin(), umiCols.end());
		}
		return cols;
	};

	TargetTables ret;

	//sample table
	//c_AveragedFrac is from the chosen count, c_ReadFrac and c_UmiFrac are always from reads and UMIs
	VecStr sampCols = withUmiCols(VecStr{"s_Sample", "p_name", "h_popUID", "p_TotalPopulationSampCnt", "h_AATyped", "h_PopFrac", "h_SumOfAllFracs",
		"h_AvgFracFoundAt", "h_ReadFrac", "h_SampCnt", "h_SampFrac", "h_ReadCnt", "h_ClusterCnt", "h_Consensus",
		"s_Name", "s_ReadCntTotUsed", "s_FinalClusterCnt", "s_COI"}, "h_ReadCnt", VecStr{"h_UmiFrac", "h_UmiCnt"});
	sampCols = withUmiCols(sampCols, "s_ReadCntTotUsed", VecStr{"s_UmiCntTotUsed"});
	for (const auto & group : metaGroups_) {
		sampCols.emplace_back("s_" + group);
	}
	addOtherVec(sampCols, withUmiCols(VecStr{"c_clusterID", "c_name", "c_AveragedFrac", "c_ReadFrac", "c_ReadCnt", "c_RepCnt"}, "c_ReadCnt", VecStr{"c_UmiFrac", "c_UmiCnt"}));
	ret.sampInfo_ = table(sampCols);
	for (const auto & sample : samples) {
		const auto & detected = target.detected_.at(sample);
		const auto & totals = sampleTotals.at(sample);
		for (const auto clusPos : iter::range(detected.size())) {
			const double countFrac = frac(detected[clusPos].count_, totals.count_);
			auto row = toVecStr(sample, target.name_);
			addOtherVec(row, popInfoCols(detected[clusPos].hapId_));
			addOtherVec(row, toVecStr(sample, totals.reads_));
			if (hasUmis_) {
				row.emplace_back(estd::to_string(totals.umis_));
			}
			addOtherVec(row, toVecStr(detected.size(), detected.size()));
			for (const auto & group : metaGroups_) {
				row.emplace_back(metaValue(sample, group));
			}
			addOtherVec(row, toVecStr(clusPos, njh::pasteAsStr(sample, ".", clusPos, "_f", countFrac), countFrac,
					frac(detected[clusPos].reads_, totals.reads_), detected[clusPos].reads_));
			if (hasUmis_) {
				addOtherVec(row, toVecStr(frac(detected[clusPos].umis_, totals.umis_), detected[clusPos].umis_));
			}
			row.emplace_back("1");
			ret.sampInfo_.content_.emplace_back(row);
		}
	}

	//population table
	const auto summary = genPopSummary(target, samples);
	const auto coiMean = summary.coiMean_;
	const auto coiMedian = summary.coiMedian_;
	const auto coiMin = summary.coiMin_;
	const auto coiMax = summary.coiMax_;
	const auto he = summary.he_;

	VecStr popCols = withUmiCols(VecStr{"h_popUID", "p_Name", "p_TotalInputReadCnt", "p_TotalInputClusterCnt", "p_TotalPopulationSampCnt", "p_TotalHaplotypes",
		"p_ExpectedHeterozygosity", "p_meanCoi", "p_medianCoi", "p_minCoi", "p_maxCoi"}, "p_TotalInputReadCnt", VecStr{"p_TotalInputUmiCnt"});
	for (const auto & group : metaGroups_) {
		popCols.emplace_back("g_" + group + "_subGroupCounts");
		popCols.emplace_back("g_" + group + "_subGroupFracs");
	}
	addOtherVec(popCols, withUmiCols(VecStr{"h_PopFrac", "h_AATyped", "h_SumOfAllFracs", "h_AvgFracFoundAt", "h_ReadFrac", "h_SampCnt", "h_SampFrac", "h_ReadCnt", "h_ClusterCnt", "h_clusterNames", "h_Consensus"},
			"h_ReadCnt", VecStr{"h_UmiFrac", "h_UmiCnt"}));
	ret.popInfo_ = table(popCols);
	VecStr hapNames;
	for (const auto & stats : hapStats) {
		const auto hapId = stats.first;
		const auto & hap = stats.second;
		const double hapSampleCnt = hap.samples_.size();
		hapNames.emplace_back(target.hapNames_.at(hapId));
		auto row = toVecStr(target.hapNames_.at(hapId), target.name_, totalReads);
		if (hasUmis_) {
			row.emplace_back(estd::to_string(totalUmis));
		}
		addOtherVec(row, toVecStr(totalClusters, samples.size(), hapStats.size(), he, coiMean, coiMedian, coiMin, coiMax));
		for (const auto & group : metaGroups_) {
			std::map<std::string, uint32_t> counts;
			for (const auto & sample : hap.samples_) {
				++counts[metaValue(sample, group)];
			}
			std::string countsStr;
			std::string fracsStr;
			for (const auto & count : counts) {
				countsStr += njh::pasteAsStr(count.first, ":", count.second, ";");
				fracsStr += njh::pasteAsStr(count.first, ":", count.second / hapSampleCnt, ";");
			}
			addOtherVec(row, VecStr{countsStr, fracsStr});
		}
		addOtherVec(row, toVecStr(hap.sumOfFracs_ / sampleCnt, "", hap.sumOfFracs_, hap.sumOfFracs_ / hapSampleCnt,
				frac(hap.reads_, totalReads), hap.samples_.size(), hapSampleCnt / sampleCnt, hap.reads_));
		if (hasUmis_) {
			addOtherVec(row, toVecStr(frac(hap.umis_, totalUmis), hap.umis_));
		}
		addOtherVec(row, toVecStr(hap.samples_.size(), njh::conToStr(hap.clusterNames_, ","), target.hapSeqs_.at(hapId)));
		ret.popInfo_.content_.emplace_back(row);
	}

	//haplotype by sample table
	njh::sort(hapNames);
	VecStr hapIdCols{"#PopUID"};
	addOtherVec(hapIdCols, samples);
	ret.hapIdTab_ = table(hapIdCols);
	std::unordered_map<std::string, uint32_t> hapRowPos;
	for (const auto & hapName : hapNames) {
		hapRowPos[hapName] = ret.hapIdTab_.content_.size();
		VecStr row(hapIdCols.size(), "0");
		row[0] = hapName;
		ret.hapIdTab_.content_.emplace_back(row);
	}
	for (const auto samplePos : iter::range(samples.size())) {
		const auto total = sampleTotals.at(samples[samplePos]).count_;
		for (const auto & hap : target.detected_.at(samples[samplePos])) {
			ret.hapIdTab_.content_[hapRowPos.at(target.hapNames_.at(hap.hapId_))][samplePos + 1] = estd::to_string(frac(hap.count_, total));
		}
	}
	return ret;
}

PmoProject::PopSummary PmoProject::genPopSummary(const Target & target, const VecStr & samples) const {
	PopSummary ret;
	std::map<uint32_t, uint32_t> samplesPerHap;
	std::vector<uint32_t> cois;
	for (const auto & sample : samples) {
		const auto & detected = target.detected_.at(sample);
		for (const auto & hap : detected) {
			ret.totalReads_ += hap.reads_;
			ret.totalUmis_ += hap.umis_;
			++samplesPerHap[hap.hapId_];
		}
		ret.totalClusters_ += detected.size();
		cois.emplace_back(detected.size());
	}
	ret.haplotypes_ = samplesPerHap.size();
	if (!cois.empty()) {
		std::sort(cois.begin(), cois.end());
		ret.coiMean_ = std::accumulate(cois.begin(), cois.end(), 0.0) / cois.size();
		ret.coiMedian_ = 0 == cois.size() % 2 ? (cois[cois.size() / 2 - 1] + cois[cois.size() / 2]) / 2.0 : cois[cois.size() / 2];
		ret.coiMin_ = cois.front();
		ret.coiMax_ = cois.back();
	}
	//he = [n/(n - 1)][1 - sum(pi^2)]
	double sumOfSquares = 0;
	for (const auto & hap : samplesPerHap) {
		sumOfSquares += std::pow(hap.second / static_cast<double>(ret.totalClusters_), 2);
	}
	ret.he_ = ret.totalClusters_ > 1 ? (ret.totalClusters_ / (ret.totalClusters_ - 1.0)) * (1 - sumOfSquares) : 0;
	return ret;
}

const PmoProject::TargetTables & PmoProject::targetTables(const std::string & target) {
	std::lock_guard<std::mutex> lock(tablesMut_);
	auto search = tablesByTarget_.find(target);
	if (tablesByTarget_.end() != search) {
		return search->second;
	}
	return tablesByTarget_.emplace(target, genTables(targets_.at(target), sampleNames(target))).first->second;
}

void PmoProject::computeGroup(const std::string & target, const std::string & group) {
	auto & subGroupTabs = tablesBySubGroup_[target][group];
	std::map<std::string, std::set<std::string>> popUids;
	for (const auto & subGroup : subGroupNames(target, group)) {
		auto & tabs = subGroupTabs[subGroup];
		tabs = genTables(targets_.at(target), subGroupSampleNames(target, group, subGroup));
		auto uids = tabs.popInfo_.getColumn("h_popUID");
		popUids[subGroup] = std::set<std::string>(uids.begin(), uids.end());
	}
	VecStr groupInfoCols{"g_GroupName", "p_TotalInputReadCnt", "p_TotalInputClusterCnt", "p_TotalPopulationSampCnt",
		"p_TotalHaplotypes", "p_TotalUniqueHaplotypes", "p_ExpectedHeterozygosity", "p_meanCoi", "p_medianCoi", "p_minCoi", "p_maxCoi", "g_hapsFoundOnlyInThisGroup"};
	if (hasUmis_) {
		groupInfoCols.insert(groupInfoCols.begin() + 2, "p_TotalInputUmiCnt");
	}
	table groupTab(groupInfoCols);
	for (auto & subGroup : subGroupTabs) {
		VecStr unique;
		for (const auto & uid : popUids[subGroup.first]) {
			bool found = false;
			for (const auto & other : popUids) {
				if (other.first != subGroup.first && njh::in(uid, other.second)) {
					found = true;
					break;
				}
			}
			if (!found) {
				unique.emplace_back(uid);
			}
		}
		const auto groupName = group + ":" + subGroup.first;
		auto & popInfo = subGroup.second.popInfo_;
		popInfo.addColumn({groupName}, "g_GroupName");
		popInfo.addColumn({njh::conToStr(unique)}, "g_hapsFoundOnlyInThisGroup");
		popInfo.addColumn({estd::to_string(unique.size())}, "p_TotalUniqueHaplotypes");
		groupTab.rbind(popInfo.getColumns(groupInfoCols), false);

		auto & sampInfo = subGroup.second.sampInfo_;
		auto sampCols = sampInfo.columnNames_;
		removeElement(sampCols, std::string("s_Sample"));
		VecStr outCols{"s_Sample", "g_GroupName"};
		addOtherVec(outCols, sampCols);
		sampInfo.addColumn({groupName}, "g_GroupName");
		sampInfo = sampInfo.getColumns(outCols);
	}
	groupTab = groupTab.getUniqueRows();
	groupTab.sortTable("g_GroupName", false);
	groupInfoByTarget_[target][group] = groupTab;
}

const PmoProject::TargetTables & PmoProject::subGroupTables(const std::string & target, const std::string & group, const std::string & subGroup) {
	std::lock_guard<std::mutex> lock(tablesMut_);
	if (!njh::in(group, groupInfoByTarget_[target])) {
		computeGroup(target, group);
	}
	return tablesBySubGroup_.at(target).at(group).at(subGroup);
}

const table & PmoProject::groupInfo(const std::string & target, const std::string & group) {
	std::lock_guard<std::mutex> lock(tablesMut_);
	if (!njh::in(group, groupInfoByTarget_[target])) {
		computeGroup(target, group);
	}
	return groupInfoByTarget_.at(target).at(group);
}

table PmoProject::targetsInfo() {
	table ret(VecStr{"target", "forward_primer", "reverse_primer", "fake_primers", "samples", "haplotypes", "reads", "expected_heterozygosity", "mean_coi", "max_coi"});
	for (const auto & target : targets_) {
		//the same values as the target's popInfo_ without building its tables
		const auto summary = genPopSummary(target.second, sampleNames(target.first));
		const bool hasData = summary.haplotypes_ > 0;
		ret.content_.emplace_back(toVecStr(target.first, target.second.forwardPrimer_, target.second.reversePrimer_, target.second.fakePrimers_ ? "yes" : "no", target.second.detected_.size(), summary.haplotypes_,
				hasData ? estd::to_string(summary.totalReads_) : "0",
				hasData ? estd::to_string(summary.he_) : "0",
				hasData ? estd::to_string(summary.coiMean_) : "0",
				hasData ? estd::to_string(summary.coiMax_) : "0"));
		if (hasUmis_) {
			ret.content_.back().insert(ret.content_.back().begin() + 7, hasData ? estd::to_string(summary.totalUmis_) : "0");
		}
		if (hasTargetGeneNames_) {
			ret.content_.back().insert(ret.content_.back().begin() + 1, target.second.geneName_.empty() ? "NA" : target.second.geneName_);
		}
	}
	if (hasUmis_) {
		ret.columnNames_.insert(ret.columnNames_.begin() + 7, "umis");
		ret.setColNamePositions();
	}
	if (hasTargetGeneNames_) {
		ret.columnNames_.insert(ret.columnNames_.begin() + 1, "gene_name");
		ret.setColNamePositions();
	}
	return ret;
}

table PmoProject::librarySamplesInfo() const {
	VecStr cols{"library_sample", "specimen", "targets_detected", "total_reads"};
	if (hasUmis_) {
		cols.emplace_back("total_umis");
	}
	for (const auto & group : metaGroups_) {
		cols.emplace_back(group);
	}
	table ret(cols);
	for (const auto & sample : librarySamples_) {
		uint32_t targetsDetected = 0;
		uint64_t reads = 0;
		uint64_t umis = 0;
		for (const auto & target : targets_) {
			auto detected = target.second.detected_.find(sample);
			if (target.second.detected_.end() != detected) {
				++targetsDetected;
				for (const auto & hap : detected->second) {
					reads += hap.reads_;
					umis += hap.umis_;
				}
			}
		}
		auto row = toVecStr(sample, specimenNames_.at(sample), targetsDetected, reads);
		if (hasUmis_) {
			row.emplace_back(estd::to_string(umis));
		}
		for (const auto & group : metaGroups_) {
			row.emplace_back(metaValue(sample, group));
		}
		ret.content_.emplace_back(row);
	}
	return ret;
}

std::string PmoProject::popSeqsFasta(const std::string & target) {
	const auto & popInfo = targetTables(target).popInfo_;
	const auto uidCol = popInfo.getColPos("h_popUID");
	const auto fracCol = popInfo.getColPos("h_AvgFracFoundAt");
	const auto seqCol = popInfo.getColPos("h_Consensus");
	std::stringstream ret;
	for (const auto & row : popInfo.content_) {
		ret << ">" << row[uidCol] << "_f" << row[fracCol] << "\n" << row[seqCol] << "\n";
	}
	return ret.str();
}

std::string PmoProject::sampleSeqsFasta(const std::string & target, const std::string & sample) const {
	const auto & tar = targets_.at(target);
	const auto & detected = tar.detected_.at(sample);
	uint64_t total = 0;
	for (const auto & hap : detected) {
		total += hap.count_;
	}
	std::stringstream ret;
	for (const auto clusPos : iter::range(detected.size())) {
		ret << ">" << sample << "." << clusPos << "_f" << (0 == total ? 0.0 : detected[clusPos].count_ / static_cast<double>(total)) << "\n"
				<< tar.hapSeqs_.at(detected[clusPos].hapId_) << "\n";
	}
	return ret.str();
}

VecStr PmoProject::librarySampleNames() const {
	return librarySamples_;
}

bool PmoProject::hasLibrarySample(const std::string & sample) const {
	return njh::in(sample, specimenNames_);
}

table PmoProject::sampleAcrossTargets(const std::string & sample) {
	VecStr cols{"s_Sample", "p_name", "h_popUID", "c_clusterID", "c_AveragedFrac", "c_ReadCnt", "s_ReadCntTotUsed", "s_COI",
		"h_SampCnt", "h_SampFrac", "h_PopFrac", "p_TotalPopulationSampCnt", "h_Consensus"};
	if (hasUmis_) {
		cols.insert(cols.begin() + 7, "s_UmiCntTotUsed");
		cols.insert(cols.begin() + 6, "c_UmiCnt");
	}
	table ret(cols);
	for (const auto & target : targets_) {
		if (!njh::in(sample, target.second.detected_)) {
			continue;
		}
		const auto & sampInfo = targetTables(target.first).sampInfo_;
		const auto sampleCol = sampInfo.getColPos("s_Sample");
		std::vector<uint32_t> colPositions;
		for (const auto & col : cols) {
			colPositions.emplace_back(sampInfo.getColPos(col));
		}
		for (const auto & row : sampInfo.content_) {
			if (row[sampleCol] == sample) {
				VecStr outRow;
				for (const auto colPos : colPositions) {
					outRow.emplace_back(row[colPos]);
				}
				ret.content_.emplace_back(outRow);
			}
		}
	}
	return ret;
}

VecStr PmoProject::targetsNotDetected(const std::string & sample) const {
	VecStr ret;
	for (const auto & target : targets_) {
		if (!njh::in(sample, target.second.detected_)) {
			ret.emplace_back(target.first);
		}
	}
	return ret;
}

std::map<std::string, std::string> PmoProject::sampleMeta(const std::string & sample) const {
	std::map<std::string, std::string> ret;
	auto search = meta_.find(sample);
	if (meta_.end() != search) {
		ret = search->second;
	}
	ret["specimen_name"] = specimenNames_.at(sample);
	return ret;
}

std::string PmoProject::sampleAcrossTargetsFasta(const std::string & sample) const {
	std::stringstream ret;
	for (const auto & target : targets_) {
		auto detected = target.second.detected_.find(sample);
		if (target.second.detected_.end() == detected) {
			continue;
		}
		uint64_t total = 0;
		for (const auto & hap : detected->second) {
			total += hap.count_;
		}
		for (const auto clusPos : iter::range(detected->second.size())) {
			ret << ">" << target.first << "." << clusPos << "_f" << (0 == total ? 0.0 : detected->second[clusPos].count_ / static_cast<double>(total)) << "\n"
					<< target.second.hapSeqs_.at(detected->second[clusPos].hapId_) << "\n";
		}
	}
	return ret.str();
}

VecStr PmoProject::metaGroupNames() const {
	return metaGroups_;
}

VecStr PmoProject::metaSubGroupNames(const std::string & group) const {
	std::set<std::string> ret;
	for (const auto & sample : librarySamples_) {
		ret.emplace(metaValue(sample, group));
	}
	return VecStr(ret.begin(), ret.end());
}

bool PmoProject::hasMetaSubGroup(const std::string & group, const std::string & subGroup) const {
	return njh::in(group, metaGroups_) && njh::in(subGroup, metaSubGroupNames(group));
}

VecStr PmoProject::metaSubGroupSampleNames(const std::string & group, const std::string & subGroup) const {
	VecStr ret;
	for (const auto & sample : librarySamples_) {
		if (subGroup == metaValue(sample, group)) {
			ret.emplace_back(sample);
		}
	}
	return ret;
}

Json::Value PmoProject::genHaplotypeRainbow(const VecStr & samples, const std::set<std::string> & targets) const {
	const auto skipTarget = [&targets](const std::string & target) {
		return !targets.empty() && !njh::in(target, targets);
	};
	VecStr withData;
	VecStr withoutData;
	for (const auto & sample : samples) {
		bool detected = false;
		for (const auto & target : targets_) {
			if (!skipTarget(target.first) && njh::in(sample, target.second.detected_)) {
				detected = true;
				break;
			}
		}
		(detected ? withData : withoutData).emplace_back(sample);
	}
	std::unordered_map<std::string, uint32_t> samplePositions;
	for (const auto pos : iter::range(withData.size())) {
		samplePositions[withData[pos]] = pos;
	}

	Json::Value ret;
	ret["samples"] = njh::json::toJson(withData);
	ret["samplesWithoutData"] = njh::json::toJson(withoutData);
	auto & targetsOut = ret["targets"];
	targetsOut = Json::arrayValue;
	auto & calls = ret["calls"];
	calls = Json::arrayValue;
	uint32_t targetPos = 0;
	for (const auto & target : targets_) {
		if (skipTarget(target.first)) {
			continue;
		}
		std::map<uint32_t, uint32_t> sampleCounts;
		for (const auto & detected : target.second.detected_) {
			if (njh::in(detected.first, samplePositions)) {
				for (const auto & hap : detected.second) {
					++sampleCounts[hap.hapId_];
				}
			}
		}
		auto hapIds = njh::getVecOfMapKeys(sampleCounts);
		std::sort(hapIds.begin(), hapIds.end(), [&sampleCounts, &target](uint32_t first, uint32_t second) {
			if (sampleCounts.at(first) != sampleCounts.at(second)) {
				return sampleCounts.at(first) > sampleCounts.at(second);
			}
			return target.second.hapNames_.at(first) < target.second.hapNames_.at(second);
		});
		std::unordered_map<uint32_t, uint32_t> rankByHapId;
		Json::Value targetOut;
		targetOut["name"] = target.first;
		targetOut["haps"] = Json::arrayValue;
		targetOut["hapSampleCounts"] = Json::arrayValue;
		for (const auto rank : iter::range(hapIds.size())) {
			rankByHapId[hapIds[rank]] = rank;
			targetOut["haps"].append(target.second.hapNames_.at(hapIds[rank]));
			targetOut["hapSampleCounts"].append(sampleCounts.at(hapIds[rank]));
		}
		uint32_t typedSamples = 0;
		for (const auto & detected : target.second.detected_) {
			auto samplePos = samplePositions.find(detected.first);
			if (samplePositions.end() == samplePos) {
				continue;
			}
			++typedSamples;
			for (const auto & hap : detected.second) {
				calls.append(samplePos->second);
				calls.append(targetPos);
				calls.append(rankByHapId.at(hap.hapId_));
				calls.append(hap.count_);
			}
		}
		targetOut["samples"] = typedSamples;
		targetsOut.append(targetOut);
		++targetPos;
	}

	ret["hasAminoAcidCalls"] = hasAminoAcidCalls_;
	ret["countName"] = countName();
	ret["metaFields"] = njh::json::toJson(metaGroups_);
	auto & sampleMetaOut = ret["sampleMeta"];
	sampleMetaOut = Json::arrayValue;
	for (const auto & sample : withData) {
		Json::Value values = Json::arrayValue;
		for (const auto & group : metaGroups_) {
			values.append(metaValue(sample, group));
		}
		sampleMetaOut.append(values);
	}
	return ret;
}

const Json::Value & PmoProject::haplotypeRainbow(const std::string & group, const std::string & subGroup) {
	std::lock_guard<std::mutex> lock(tablesMut_);
	const auto key = std::make_pair(group, subGroup);
	auto search = rainbows_.find(key);
	if (rainbows_.end() != search) {
		return search->second;
	}
	return rainbows_.emplace(key, genHaplotypeRainbow(group.empty() ? librarySamples_ : metaSubGroupSampleNames(group, subGroup))).first->second;
}

VecStr PmoProject::knownLibrarySamples(const VecStr & samples) const {
	std::unordered_set<std::string> wanted(samples.begin(), samples.end());
	VecStr ret;
	for (const auto & sample : librarySamples_) {
		if (njh::in(sample, wanted)) {
			ret.emplace_back(sample);
		}
	}
	return ret;
}

std::set<std::string> PmoProject::knownTargets(const VecStr & targets) const {
	std::set<std::string> ret;
	for (const auto & target : targets) {
		if (njh::in(target, targets_)) {
			ret.emplace(target);
		}
	}
	return ret;
}

Json::Value PmoProject::haplotypeRainbowFor(const VecStr & samples, const VecStr & targets) const {
	return genHaplotypeRainbow(knownLibrarySamples(samples), knownTargets(targets));
}

PmoProject::SampleDistanceCalcs PmoProject::calcSampleDistances(const VecStr & samples, const VecStr & targets, const HapsSampleClustering::Pars & pars) const {
	SampleDistanceCalcs ret;
	const auto chosenSamples = knownLibrarySamples(samples);
	const auto chosenTargets = knownTargets(targets);
	const std::unordered_set<std::string> chosenSampleSet(chosenSamples.begin(), chosenSamples.end());
	std::vector<HapsEncodedMatrix::SampTarHapAbund> rows;
	std::unordered_set<std::string> withData;
	for (const auto & target : targets_) {
		if (!chosenTargets.empty() && !njh::in(target.first, chosenTargets)) {
			continue;
		}
		for (const auto & detected : target.second.detected_) {
			if (!njh::in(detected.first, chosenSampleSet)) {
				continue;
			}
			withData.emplace(detected.first);
			std::map<uint32_t, uint64_t> countByHapId;
			uint64_t total = 0;
			for (const auto & hap : detected.second) {
				countByHapId[hap.hapId_] += hap.count_;
				total += hap.count_;
			}
			for (const auto & hap : countByHapId) {
				rows.emplace_back(HapsEncodedMatrix::SampTarHapAbund{detected.first, target.first, estd::to_string(hap.first),
						total > 0 ? hap.second / static_cast<double>(total) : 1.0 / countByHapId.size()});
			}
		}
	}
	for (const auto & sample : chosenSamples) {
		if (!njh::in(sample, withData)) {
			ret.samplesWithoutData_.emplace_back(sample);
		}
	}
	if (withData.size() < 2) {
		ret.error_ = njh::pasteAsStr("need at least 2 samples with haplotypes in the chosen targets, there are ", withData.size());
		return ret;
	}
	if (withData.size() > maxSampleDistanceSamples) {
		ret.error_ = njh::pasteAsStr("at most ", maxSampleDistanceSamples, " samples can be compared, there are ", withData.size(), " with haplotypes in the chosen targets");
		return ret;
	}
	HapsEncodedMatrix::SetWithExternalPars hapsPars;
	hapsPars.numThreads = pars.numThreads_;
	ret.haps_ = std::make_unique<HapsEncodedMatrix>(rows, hapsPars);
	ret.measures_ = std::make_unique<HapsSampleClustering::Measures>(HapsSampleClustering::calcMeasures(*ret.haps_));
	return ret;
}

PmoProject::SampleDistances PmoProject::sampleDistances(const VecStr & samples, const VecStr & targets, const HapsSampleClustering::Pars & pars, uint64_t maxPairs) const {
	SampleDistances ret;
	auto calcs = calcSampleDistances(samples, targets, pars);
	ret.samplesWithoutData_ = calcs.samplesWithoutData_;
	if (!calcs.error_.empty()) {
		ret.error_ = calcs.error_;
		return ret;
	}
	const auto & haps = *calcs.haps_;
	const auto & measures = *calcs.measures_;
	const auto clusters = HapsSampleClustering::cluster(haps, measures, pars);
	const auto distances = HapsSampleClustering::distances(measures, pars.measure_, pars.numThreads_);
	const uint32_t sampleCount = haps.sampNamesVec_.size();
	ret.targetCount_ = haps.tarNamesVec_.size();
	ret.pairCount_ = static_cast<uint64_t>(sampleCount) * (sampleCount - 1) / 2;

	//groups numbered by size, largest first
	std::vector<uint32_t> groupIds;
	for (const auto & group : clusters.groupIndexes_) {
		if (HapsSampleClustering::noGroup != group.first) {
			groupIds.emplace_back(group.first);
		}
	}
	std::stable_sort(groupIds.begin(), groupIds.end(), [&clusters](uint32_t first, uint32_t second) {
		return clusters.groupIndexes_.at(first).size() > clusters.groupIndexes_.at(second).size();
	});
	ret.groupCount_ = groupIds.size();
	const auto nameWidth = estd::to_string(groupIds.size()).size();
	std::unordered_map<uint32_t, std::string> nameByGroupId;
	for (const auto pos : iter::range(groupIds.size())) {
		auto name = estd::to_string(pos + 1);
		//zero padded so they sort as text
		nameByGroupId[groupIds[pos]] = std::string(nameWidth - name.size(), '0') + name;
	}
	VecStr groupNames(sampleCount);
	std::vector<uint32_t> noGroupSamples;
	std::vector<uint32_t> lowCoverageSamples;
	for (uint32_t pos = 0; pos < sampleCount; ++pos) {
		if (clusters.lowCoverage_[pos]) {
			groupNames[pos] = "low_coverage";
			lowCoverageSamples.emplace_back(pos);
		} else if (HapsSampleClustering::noGroup == clusters.groups_[pos]) {
			groupNames[pos] = "nogroup";
			noGroupSamples.emplace_back(pos);
		} else {
			groupNames[pos] = nameByGroupId.at(clusters.groups_[pos]);
		}
	}

	//sample order, average linkage within each group
	const double missingDistance = HapsSampleClustering::Measure::ccc == pars.measure_ ? 2 : 1;
	std::vector<uint32_t> order;
	for (const auto & groupId : groupIds) {
		addOtherVec(order, HapsSampleClustering::averageLinkageOrder(clusters.groupIndexes_.at(groupId), distances, missingDistance));
	}
	addOtherVec(order, HapsSampleClustering::averageLinkageOrder(noGroupSamples, distances, missingDistance));
	addOtherVec(order, HapsSampleClustering::averageLinkageOrder(lowCoverageSamples, distances, missingDistance));
	for (const auto & pos : order) {
		ret.order_.emplace_back(haps.sampNamesVec_[pos]);
		ret.groupBySample_.emplace_back(groupNames[pos]);
	}

	const auto numToStr = [](double num) {
		if (std::isnan(num)) {
			return std::string("NA");
		}
		std::stringstream ss;
		ss << num;
		return ss.str();
	};

	//per sample
	{
		ret.samples_ = table(concatVecs(VecStr{"sample", "distance_group", "targets_typed", "loci_coverage"}, metaGroups_));
		const auto targetsPerSample = haps.getNumberTargetsPerSample();
		const auto coveragePerSample = haps.getTargetCoveragePerSample();
		for (const auto & pos : order) {
			const auto & sample = haps.sampNamesVec_[pos];
			VecStr row{sample, groupNames[pos], estd::to_string(targetsPerSample.at(sample)), numToStr(coveragePerSample.at(sample))};
			for (const auto & group : metaGroups_) {
				row.emplace_back(metaValue(sample, group));
			}
			ret.samples_.content_.emplace_back(row);
		}
	}
	//per group, the pairs within it
	{
		ret.groups_ = table(VecStr{"group", "sample_count",
				"min_ccc", "median_ccc", "mean_ccc", "max_ccc",
				"min_rmse", "median_rmse", "mean_rmse", "max_rmse",
				"min_jaccard", "median_jaccard", "mean_jaccard", "max_jaccard"});
		for (const auto & groupId : groupIds) {
			VecStr row{nameByGroupId.at(groupId), estd::to_string(clusters.groupIndexes_.at(groupId).size())};
			for (const auto & stats : {clusters.cccStats_.at(groupId), clusters.rmseStats_.at(groupId), clusters.jaccardStats_.at(groupId)}) {
				for (const auto & stat : VecStr{"min", "median", "mean", "max"}) {
					row.emplace_back(numToStr(stats.at(stat)));
				}
			}
			ret.groups_.content_.emplace_back(row);
		}
		for (const auto & ungrouped : std::vector<std::pair<std::string, uint32_t>>{{"nogroup", noGroupSamples.size()}, {"low_coverage", lowCoverageSamples.size()}}) {
			if (ungrouped.second > 0) {
				VecStr row{ungrouped.first, estd::to_string(ungrouped.second)};
				addOtherVec(row, VecStr(12, "NA"));
				ret.groups_.content_.emplace_back(row);
			}
		}
	}
	//the closest pairs that share targets
	{
		struct PairDist {
			uint32_t first_;
			uint32_t second_;
			double dist_;
		};
		std::vector<PairDist> pairs;
		for (uint32_t first = 0; first < sampleCount; ++first) {
			for (uint32_t second = first + 1; second < sampleCount; ++second) {
				if (measures.cccRmse_.targets_shared[first][second] > 0) {
					const auto dist = distances[first][second];
					pairs.emplace_back(PairDist{first, second, std::isnan(dist) ? missingDistance : dist});
				}
			}
		}
		const auto pairDistLess = [](const PairDist & first, const PairDist & second) {
			if (first.dist_ != second.dist_) {
				return first.dist_ < second.dist_;
			}
			return first.first_ == second.first_ ? first.second_ < second.second_ : first.first_ < second.first_;
		};
		ret.sharingPairCount_ = pairs.size();
		if (pairs.size() > maxPairs) {
			std::partial_sort(pairs.begin(), pairs.begin() + maxPairs, pairs.end(), pairDistLess);
			pairs.resize(maxPairs);
		} else {
			std::sort(pairs.begin(), pairs.end(), pairDistLess);
		}
		const auto numOrNull = [](double num) {
			return std::isnan(num) ? Json::Value(Json::nullValue) : Json::Value(num);
		};
		auto & tab = ret.pairs_["tab"];
		tab = Json::arrayValue;
		for (const auto & pair : pairs) {
			Json::Value row;
			row["sample1"] = haps.sampNamesVec_[pair.first_];
			row["sample2"] = haps.sampNamesVec_[pair.second_];
			row["group1"] = groupNames[pair.first_];
			row["group2"] = groupNames[pair.second_];
			row["targets_shared"] = measures.cccRmse_.targets_shared[pair.first_][pair.second_];
			row["ccc"] = numOrNull(measures.cccRmse_.ccc[pair.first_][pair.second_]);
			row["rmse"] = numOrNull(measures.cccRmse_.rmse[pair.first_][pair.second_]);
			row["jaccard"] = numOrNull(measures.jaccard_[pair.first_][pair.second_]);
			tab.append(row);
		}
		ret.pairs_["columnNames"] = njh::json::toJson(VecStr{"sample1", "sample2", "group1", "group2", "targets_shared", "ccc", "rmse", "jaccard"});
		ret.pairs_["numericColNames"] = njh::json::toJson(VecStr{"targets_shared", "ccc", "rmse", "jaccard"});
		ret.pairs_["mainColName"] = "sample1";
		ret.pairs_["initialVisibleColumns"] = Json::arrayValue;
		ret.pairs_["hideOnStartColNames"] = Json::arrayValue;
	}
	return ret;
}

std::string PmoProject::sampleDistancePairs(const VecStr & samples, const VecStr & targets, const HapsSampleClustering::Pars & pars) const {
	auto calcs = calcSampleDistances(samples, targets, pars);
	if (!calcs.error_.empty()) {
		return "";
	}
	const auto & haps = *calcs.haps_;
	const auto & measures = *calcs.measures_;
	const uint32_t sampleCount = haps.sampNamesVec_.size();
	std::stringstream out;
	out << "sample1\tsample2\ttargets_shared\tccc\trmse\tjaccard\n";
	for (uint32_t first = 0; first < sampleCount; ++first) {
		for (uint32_t second = first + 1; second < sampleCount; ++second) {
			const auto targetsShared = measures.cccRmse_.targets_shared[first][second];
			out << haps.sampNamesVec_[first] << "\t" << haps.sampNamesVec_[second] << "\t" << targetsShared;
			if (0 == targetsShared) {
				out << "\tNA\tNA\tNA\n";
			} else {
				out << "\t" << measures.cccRmse_.ccc[first][second]
						<< "\t" << measures.cccRmse_.rmse[first][second]
						<< "\t" << measures.jaccard_[first][second] << "\n";
			}
		}
	}
	return out.str();
}

bool PmoProject::hasAminoAcidCalls() const {
	return hasAminoAcidCalls_;
}

PmoProject::AminoAcidTables PmoProject::genAminoAcidTables(const VecStr & samples, const std::set<std::string> & targets) const {
	//a position is a transcript and 1-based amino acid position
	using Position = std::pair<std::string, uint32_t>;
	struct AlleleCounts {
		uint32_t haps_{0};
		uint32_t samples_{0};
		double fracSum_{0};
	};
	struct PositionCounts {
		std::string gene_;
		std::string geneName_;
		std::string refAA_;
		std::set<std::string> targets_;
		uint32_t samples_{0};
		uint32_t haps_{0};
		std::map<std::string, AlleleCounts> alleles_;
	};
	struct SampleAllele {
		uint64_t count_{0}; /**< reads or UMIs, what the frequencies come from*/
		uint64_t reads_{0};
		uint64_t umis_{0};
		uint32_t haps_{0};
	};
	std::map<Position, PositionCounts> positions;
	//key1 = position, key2 = target, key3 = amino acid
	using SampleCalls = std::map<Position, std::map<std::string, std::map<std::string, SampleAllele>>>;
	auto genSampleCalls = [this, &positions, &targets](const std::string & sample) {
		SampleCalls ret;
		for (const auto & target : targets_) {
			if (!targets.empty() && !njh::in(target.first, targets)) {
				continue;
			}
			auto detected = target.second.detected_.find(sample);
			if (target.second.detected_.end() == detected) {
				continue;
			}
			for (const auto & hap : detected->second) {
				for (const auto & call : target.second.hapAminoAcids_.at(hap.hapId_)) {
					auto & allele = ret[Position{call.transcript_, call.pos_}][target.first][call.aa_];
					allele.count_ += hap.count_;
					allele.reads_ += hap.reads_;
					allele.umis_ += hap.umis_;
					++allele.haps_;
					auto & posCounts = positions[Position{call.transcript_, call.pos_}];
					posCounts.gene_ = call.gene_;
					posCounts.geneName_ = call.geneName_;
					posCounts.refAA_ = call.refAA_;
				}
			}
		}
		return ret;
	};
	//like combining the per target vcfs, a position uses the target typed in the most samples (first by name on ties)
	//and samples without that target use the target with the most reads for them
	std::map<Position, std::map<std::string, uint32_t>> samplesPerTarget;
	for (const auto & sample : samples) {
		for (const auto & position : genSampleCalls(sample)) {
			for (const auto & target : position.second) {
				++samplesPerTarget[position.first][target.first];
			}
		}
	}
	std::map<Position, std::string> mainTarget;
	for (const auto & position : samplesPerTarget) {
		uint32_t most = 0;
		for (const auto & target : position.second) {
			if (target.second > most) {
				most = target.second;
				mainTarget[position.first] = target.first;
			}
		}
	}
	AminoAcidTables ret;
	//the column names are set before making the table so its column positions are right
	VecStr sampleCols{"sample", "Gene_ID", "Gene_Transcript_ID", "AA_Change", "reference_AA_pos", "reference_AA", "AA", "is_reference",
			"reads", "within_sample_freq"};
	if (hasUmis_) {
		sampleCols.insert(sampleCols.begin() + 9, "umis");
	}
	if (hasGeneNames_) {
		sampleCols.insert(sampleCols.begin() + 2, "Gene");
	}
	ret.samples_ = table(sampleCols);
	for (const auto & sample : samples) {
		for (const auto & position : genSampleCalls(sample)) {
			auto bestSearch = position.second.find(mainTarget.at(position.first));
			if (position.second.end() == bestSearch) {
				uint64_t bestReads = 0;
				for (auto targetSearch = position.second.begin(); targetSearch != position.second.end(); ++targetSearch) {
					uint64_t total = 0;
					for (const auto & allele : targetSearch->second) {
						total += allele.second.count_;
					}
					if (position.second.end() == bestSearch || total > bestReads) {
						bestSearch = targetSearch;
						bestReads = total;
					}
				}
			}
			const auto & best = bestSearch->second;
			uint64_t bestReads = 0;
			uint32_t bestHaps = 0;
			for (const auto & allele : best) {
				bestReads += allele.second.count_;
				bestHaps += allele.second.haps_;
			}
			auto & posCounts = positions[position.first];
			++posCounts.samples_;
			posCounts.haps_ += bestHaps;
			posCounts.targets_.emplace(bestSearch->first);
			std::map<std::string, double> fracs;
			for (const auto & allele : best) {
				auto & counts = posCounts.alleles_[allele.first];
				counts.haps_ += allele.second.haps_;
				++counts.samples_;
				//haplotypes without reads count equally
				const double frac = bestReads > 0 ? allele.second.count_ / static_cast<double>(bestReads) : allele.second.haps_ / static_cast<double>(bestHaps);
				counts.fracSum_ += frac;
				fracs[allele.first] = frac;
			}
			//the reference first then the most frequent
			auto aas = njh::getVecOfMapKeys(fracs);
			std::stable_sort(aas.begin(), aas.end(), [&posCounts, &fracs](const std::string & first, const std::string & second) {
				if ((first == posCounts.refAA_) != (second == posCounts.refAA_)) {
					return first == posCounts.refAA_;
				}
				return fracs.at(first) > fracs.at(second);
			});
			for (const auto & aa : aas) {
				const bool isRef = aa == posCounts.refAA_;
				ret.samples_.content_.emplace_back(toVecStr(sample, posCounts.gene_, position.first.first,
						njh::pasteAsStr(posCounts.refAA_, position.first.second, isRef ? "" : aa),
						position.first.second, posCounts.refAA_, aa, isRef ? "TRUE" : "FALSE",
						best.at(aa).reads_, fracs.at(aa)));
				if (hasUmis_) {
					ret.samples_.content_.back().insert(ret.samples_.content_.back().begin() + 9, estd::to_string(best.at(aa).umis_));
				}
				if (hasGeneNames_) {
					ret.samples_.content_.back().insert(ret.samples_.content_.back().begin() + 2, posCounts.geneName_.empty() ? "NA" : posCounts.geneName_);
				}
			}
		}
	}

	VecStr changesCols{"Gene_ID", "Gene_Transcript_ID", "AA_Change", "reference_AA_pos", "reference_AA", "AA", "is_reference",
			"AlleleCount", "AlleleFrequency", "AlleleTotal", "SampleCount", "SamplePrevalence", "SampleTotal", "CoveredBy"};
	if (hasGeneNames_) {
		changesCols.insert(changesCols.begin() + 1, "Gene");
	}
	auto & changes = ret.changes_;
	changes = table(changesCols);
	for (auto & position : positions) {
		auto & posCounts = position.second;
		if (0 == posCounts.samples_) {
			continue;
		}
		posCounts.alleles_[posCounts.refAA_];
		//the reference first then the most frequent
		auto aas = njh::getVecOfMapKeys(posCounts.alleles_);
		std::stable_sort(aas.begin(), aas.end(), [&posCounts](const std::string & first, const std::string & second) {
			if ((first == posCounts.refAA_) != (second == posCounts.refAA_)) {
				return first == posCounts.refAA_;
			}
			return posCounts.alleles_.at(first).fracSum_ > posCounts.alleles_.at(second).fracSum_;
		});
		for (const auto & aa : aas) {
			const auto & counts = posCounts.alleles_.at(aa);
			const bool isRef = aa == posCounts.refAA_;
			changes.content_.emplace_back(toVecStr(posCounts.gene_, position.first.first,
					njh::pasteAsStr(posCounts.refAA_, position.first.second, isRef ? "" : aa),
					position.first.second, posCounts.refAA_, aa, isRef ? "TRUE" : "FALSE",
					counts.haps_, counts.fracSum_ / posCounts.samples_, posCounts.haps_,
					counts.samples_, counts.samples_ / static_cast<double>(posCounts.samples_), posCounts.samples_,
					njh::conToStr(posCounts.targets_, "::")));
			if (hasGeneNames_) {
				changes.content_.back().insert(changes.content_.back().begin() + 1, posCounts.geneName_.empty() ? "NA" : posCounts.geneName_);
			}
		}
	}
	return ret;
}

const PmoProject::AminoAcidTables & PmoProject::aminoAcidTables(const std::string & group, const std::string & subGroup) {
	std::lock_guard<std::mutex> lock(tablesMut_);
	const auto key = std::make_pair(group, subGroup);
	auto search = aminoAcidTables_.find(key);
	if (aminoAcidTables_.end() != search) {
		return search->second;
	}
	return aminoAcidTables_.emplace(key, genAminoAcidTables(group.empty() ? librarySamples_ : metaSubGroupSampleNames(group, subGroup))).first->second;
}

const table & PmoProject::aminoAcidChanges(const std::string & group, const std::string & subGroup) {
	return aminoAcidTables(group, subGroup).changes_;
}

const table & PmoProject::sampleAminoAcids(const std::string & group, const std::string & subGroup) {
	return aminoAcidTables(group, subGroup).samples_;
}

table PmoProject::aminoAcidChangesFor(const VecStr & samples, const VecStr & targets) const {
	return genAminoAcidTables(knownLibrarySamples(samples), knownTargets(targets)).changes_;
}

table PmoProject::sampleAminoAcidsFor(const VecStr & samples, const VecStr & targets) const {
	return genAminoAcidTables(knownLibrarySamples(samples), knownTargets(targets)).samples_;
}

}  // namespace njhseq

namespace njhseq {

PmoStageCounts::PmoStageCounts(const pmo::PortableMicrohaplotypeObject & pmoObj) {
	if (!pmoObj.read_counts_by_stage_.has_value()) {
		return;
	}
	std::unordered_map<std::string, uint32_t> stagePositions;
	std::unordered_map<std::string, uint32_t> extraPositions;
	//a stage not seen before goes right after the stage listed before it, or first when it's listed first, so lists that only have some of the stages keep the order
	const auto addStage = [this, &stagePositions](const std::string & stage, const std::string & previous) {
		auto insertAt = previous.empty() ? stages_.begin() : std::find(stages_.begin(), stages_.end(), previous) + 1;
		stages_.insert(insertAt, stage);
		stagePositions.clear();
		for (const auto pos : iter::range<uint32_t>(stages_.size())) {
			stagePositions[stages_[pos]] = pos;
		}
	};
	//first the order of the stages and extra fields
	for (const auto & run : pmoObj.read_counts_by_stage_.value()) {
		for (const auto & library : run.read_counts_by_library_sample_by_stage_) {
			if (!library.read_counts_for_targets_.has_value()) {
				continue;
			}
			for (const auto & target : library.read_counts_for_targets_.value()) {
				std::string previous;
				for (const auto & stage : target.stages_) {
					if (!njh::in(stage.stage_, stagePositions)) {
						addStage(stage.stage_, previous);
					}
					previous = stage.stage_;
					for (const auto & extra : stage.extras_) {
						if (extra.second.is_number() && !njh::in(extra.first, extraPositions)) {
							extraPositions[extra.first] = extraFields_.size();
							extraFields_.emplace_back(extra.first);
						}
					}
				}
			}
		}
	}
	std::map<std::string, uint32_t> repeated;
	for (const auto & run : pmoObj.read_counts_by_stage_.value()) {
		for (const auto & library : run.read_counts_by_library_sample_by_stage_) {
			const auto & sample = pmoObj.library_sample_info_.at(library.library_sample_id_).library_sample_name_;
			auto & libraryCounts = libraries_[sample];
			if (std::numeric_limits<uint32_t>::max() != library.total_raw_count_) {
				libraryCounts.totalRaw_ = library.total_raw_count_;
			}
			if (!library.read_counts_for_targets_.has_value()) {
				continue;
			}
			for (const auto & target : library.read_counts_for_targets_.value()) {
				const auto & targetName = pmoObj.target_info_.at(target.target_id_).target_name_;
				if (njh::in(targetName, libraryCounts.targets_)) {
					++repeated[sample];
					continue;
				}
				targets_.emplace(targetName);
				auto & counts = libraryCounts.targets_[targetName];
				for (const auto & stage : target.stages_) {
					StageCount count{stagePositions.at(stage.stage_), std::numeric_limits<uint32_t>::max() == stage.reads_ ? std::nan("") : static_cast<double>(stage.reads_), {}};
					for (const auto & extra : stage.extras_) {
						if (extra.second.is_number()) {
							count.extras_[extraPositions.at(extra.first)] = extra.second.get<double>();
						}
					}
					counts.emplace_back(count);
				}
			}
		}
	}
	for (const auto & rep : repeated) {
		std::cerr << __PRETTY_FUNCTION__ << ", warning, " << rep.first << " has more than one set of read counts by stage for " << rep.second << " targets, only using the first of each" << std::endl;
	}
}

bool PmoStageCounts::empty() const {
	return stages_.empty() && libraries_.empty();
}

bool PmoStageCounts::hasLibrarySample(const std::string & sample) const {
	return njh::in(sample, libraries_);
}

bool PmoStageCounts::hasTarget(const std::string & target) const {
	return njh::in(target, targets_);
}

Json::Value PmoStageCounts::genJson() const {
	Json::Value ret;
	ret["stages"] = njh::json::toJson(stages_);
	ret["extraFields"] = njh::json::toJson(extraFields_);
	ret["rows"] = Json::arrayValue;
	return ret;
}

Json::Value PmoStageCounts::genRow(const std::string & name, const std::optional<uint64_t> & totalRaw, const std::vector<const std::vector<StageCount> *> & counts) const {
	std::vector<double> reads(stages_.size(), 0);
	std::vector<bool> hasReads(stages_.size(), false);
	std::vector<std::vector<double>> extras(extraFields_.size(), std::vector<double>(stages_.size(), 0));
	std::vector<std::vector<bool>> hasExtras(extraFields_.size(), std::vector<bool>(stages_.size(), false));
	for (const auto & targetCounts : counts) {
		for (const auto & count : *targetCounts) {
			if (!std::isnan(count.reads_)) {
				reads[count.stage_] += count.reads_;
				hasReads[count.stage_] = true;
			}
			for (const auto & extra : count.extras_) {
				extras[extra.first][count.stage_] += extra.second;
				hasExtras[extra.first][count.stage_] = true;
			}
		}
	}
	Json::Value row;
	row["name"] = name;
	row["totalRaw"] = totalRaw.has_value() ? Json::Value(Json::UInt64(totalRaw.value())) : Json::Value(Json::nullValue);
	row["targets"] = static_cast<uint32_t>(counts.size());
	auto & readsOut = row["reads"];
	readsOut = Json::arrayValue;
	for (const auto pos : iter::range(stages_.size())) {
		readsOut.append(hasReads[pos] ? Json::Value(reads[pos]) : Json::Value(Json::nullValue));
	}
	auto & extrasOut = row["extras"];
	extrasOut = Json::objectValue;
	for (const auto extraPos : iter::range(extraFields_.size())) {
		auto & extraOut = extrasOut[extraFields_[extraPos]];
		extraOut = Json::arrayValue;
		for (const auto pos : iter::range(stages_.size())) {
			extraOut.append(hasExtras[extraPos][pos] ? Json::Value(extras[extraPos][pos]) : Json::Value(Json::nullValue));
		}
	}
	return row;
}

Json::Value PmoStageCounts::librariesJson() const {
	auto ret = genJson();
	ret["targetNames"] = njh::json::toJson(targets_);
	for (const auto & library : libraries_) {
		std::vector<const std::vector<StageCount> *> counts;
		for (const auto & target : library.second.targets_) {
			counts.emplace_back(&target.second);
		}
		ret["rows"].append(genRow(library.first, library.second.totalRaw_, counts));
	}
	return ret;
}

Json::Value PmoStageCounts::targetJson(const std::string & target) const {
	auto ret = genJson();
	ret["target"] = target;
	for (const auto & library : libraries_) {
		auto search = library.second.targets_.find(target);
		if (library.second.targets_.end() != search) {
			ret["rows"].append(genRow(library.first, library.second.totalRaw_, {&search->second}));
		}
	}
	return ret;
}

Json::Value PmoStageCounts::sampleJson(const std::string & sample) const {
	auto ret = genJson();
	ret["sample"] = sample;
	const auto & library = libraries_.at(sample);
	ret["totalRaw"] = library.totalRaw_.has_value() ? Json::Value(Json::UInt64(library.totalRaw_.value())) : Json::Value(Json::nullValue);
	for (const auto & target : library.targets_) {
		ret["rows"].append(genRow(target.first, library.totalRaw_, {&target.second}));
	}
	return ret;
}

std::string PmoStageCounts::tsv() const {
	std::stringstream out;
	out << "library_sample_name\ttotal_raw_count\ttarget_name\tstage_order\tstage\treads";
	for (const auto & extra : extraFields_) {
		out << "\t" << extra;
	}
	out << "\n";
	const auto numStr = [](double num) {
		std::stringstream ss;
		ss << std::setprecision(15) << num;
		return ss.str();
	};
	for (const auto & library : libraries_) {
		const auto totalRaw = library.second.totalRaw_.has_value() ? estd::to_string(library.second.totalRaw_.value()) : std::string("NA");
		for (const auto & target : library.second.targets_) {
			auto counts = target.second;
			std::stable_sort(counts.begin(), counts.end(), [](const StageCount & first, const StageCount & second) {
				return first.stage_ < second.stage_;
			});
			for (const auto & count : counts) {
				out << library.first << "\t" << totalRaw << "\t" << target.first << "\t" << count.stage_ + 1 << "\t" << stages_[count.stage_]
						<< "\t" << (std::isnan(count.reads_) ? std::string("NA") : numStr(count.reads_));
				for (const auto extraPos : iter::range<uint32_t>(extraFields_.size())) {
					auto search = count.extras_.find(extraPos);
					out << "\t" << (count.extras_.end() == search ? std::string("NA") : numStr(search->second));
				}
				out << "\n";
			}
		}
	}
	return out.str();
}

}  // namespace njhseq
