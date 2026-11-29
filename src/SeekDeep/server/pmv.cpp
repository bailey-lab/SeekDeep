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
#include "pmv.hpp"
#include "pcv.hpp"
#include <njhseq/IO/OutputStream.hpp>
#include <njhseq/objects/collapseObjects/SampleCollapseCollection.hpp>
#include <njhseq/objects/BioDataObject/pmo.h>
#include <unistd.h>

namespace njhseq {

//names in a PMO can have spaces and other characters in them, the requests have them url encoded
const std::string pmv::pat_name_{".+"};

pmv::pmv(const Json::Value & config) :
		njhseq::SeqApp(config) {
	resourceDir_ = config["resources"].asString();
	jsFiles_->addFiles(njh::files::gatherFiles(njh::files::make_path(resourceDir_, "pmv/js"), ".js"));
	cssFiles_->addFiles(njh::files::gatherFiles(njh::files::make_path(resourceDir_, "pmv/css"), ".css"));
	addScripts(njh::files::make_path(resourceDir_, "pmv"));
	//per process since the working directory defaults to the shared /tmp/
	seqsDir_ = njh::files::make_path(seqs_->workingDir_, njh::pasteAsStr("pmoSeqs_", getpid()));
	{
		auto pmoObj = pmo::readPmo(config["pmo"].asString());
		project_ = std::make_unique<PmoProject>(pmoObj, PmoProject::Count::reads);
		if (project_->hasUmis()) {
			umiProject_ = std::make_unique<PmoProject>(pmoObj, PmoProject::Count::umis);
		}
		stageCounts_ = std::make_unique<PmoStageCounts>(pmoObj);
	}
	if (config.isMember("numThreads")) {
		numThreads_ = std::max<uint32_t>(1, config["numThreads"].asUInt());
	}
}

PmoProject::Count pmv::requestedCount(const Session & session) const {
	if (nullptr == umiProject_) {
		return PmoProject::Count::reads;
	}
	//the page sets a cookie with the choice, UMIs when it's not set
	const auto cookies = session->get_request()->get_header("Cookie", std::string(""));
	for (auto cookie : njh::tokenizeString(cookies, ";")) {
		njh::trim(cookie);
		if (njh::beginsWith(cookie, countCookie_ + "=")) {
			return "reads" == cookie.substr(countCookie_.size() + 1) ? PmoProject::Count::reads : PmoProject::Count::umis;
		}
	}
	return PmoProject::Count::umis;
}

std::string pmv::countUid(const Session & session, const std::string & uid) const {
	return PmoProject::Count::reads == requestedCount(session) ? uid : uid + "_" + PmoProject::countName(requestedCount(session));
}

PmoProject & pmv::proj(const Session & session) {
	return PmoProject::Count::umis == requestedCount(session) ? *umiProject_ : *project_;
}

VecStr pmv::requiredOptions() const {
	return concatVecs(super::requiredOptions(), VecStr{"pmo", "resources"});
}

std::string pmv::pathPar(const Session & session, const std::string & name) {
	return restbed::Uri::decode(session->get_request()->get_path_parameter(name));
}

void pmv::respondJson(const Session & session, const Json::Value & ret) {
	auto body = njh::json::writeAsOneLine(ret);
	auto headers = HeaderFactory::initiateAppJsonHeader(body);
	headers.emplace("Connection", "close");
	session->close(restbed::OK, body, headers);
}

std::shared_ptr<const table> pmv::sampleAminoAcidsFor(const Session & session, const Json::Value & post) {
	auto & project = proj(session);
	if (post.isMember("samples")) {
		const auto toStrVec = [](const Json::Value & vals) {
			return njh::json::jsonArrayToVec<std::string>(vals, [](const Json::Value & val) {return val.asString();});
		};
		const auto samples = toStrVec(post["samples"]);
		const auto targets = toStrVec(post["targets"]);
		const auto key = project.countName() + "\t" + njh::conToStr(samples, "\n") + "\t" + njh::conToStr(targets, "\n");
		std::lock_guard<std::mutex> lock(selectedSampleAminoAcidsMut_);
		if (nullptr == selectedSampleAminoAcids_ || key != selectedSampleAminoAcidsKey_) {
			selectedSampleAminoAcids_ = std::make_shared<const table>(project.sampleAminoAcidsFor(samples, targets));
			selectedSampleAminoAcidsKey_ = key;
		}
		return selectedSampleAminoAcids_;
	}
	const auto group = post.get("group", "").asString();
	const auto subGroup = post.get("subGroup", "").asString();
	if (!group.empty() && !project.hasMetaSubGroup(group, subGroup)) {
		return nullptr;
	}
	//the project keeps the group tables, so no ownership
	return std::shared_ptr<const table>(std::shared_ptr<const table>{}, &project.sampleAminoAcids(group, subGroup));
}

void pmv::respondNotFound(const Session & session, const std::string & message) {
	std::cerr << message << std::endl;
	session->close(restbed::NOT_FOUND, message, {{"Content-Length", estd::to_string(message.size())}, {"Connection", "close"}});
}

void pmv::respondPage(const Session & session, const std::string & page) {
	auto body = genHtmlDoc(rootName_, pages_.at(page));
	session->close(restbed::OK, body, HeaderFactory::initiateTxtHtmlHeader(body));
}

std::shared_ptr<restbed::Resource> pmv::getRoute(const PathSegs & segs, std::function<void(const Session &)> handler) {
	auto resource = std::make_shared<restbed::Resource>();
	resource->set_path(UrlPathFactory::createUrl(segs));
	resource->set_method_handler("GET", std::function<void(Session)>([this, handler](Session session) {
		auto mess = messFac_->genLogMessage(__PRETTY_FUNCTION__);
		handler(session);
	}));
	return resource;
}

std::shared_ptr<restbed::Resource> pmv::postRoute(const PathSegs & segs, std::function<void(const Session &, const Json::Value &)> handler) {
	auto resource = std::make_shared<restbed::Resource>();
	resource->set_path(UrlPathFactory::createUrl(segs));
	resource->set_method_handler("POST", std::function<void(Session)>([this, handler](Session session) {
		auto mess = messFac_->genLogMessage(__PRETTY_FUNCTION__);
		size_t contentLength = session->get_request()->get_header("Content-Length", 0);
		session->fetch(contentLength, std::function<void(Session, const restbed::Bytes &)>([handler](Session ses, const restbed::Bytes & body) {
			handler(ses, bytesToJson(body));
		}));
	}));
	return resource;
}

void pmv::registerSeqs(const std::string & uid, const std::string & fasta) {
	//lock seqs_ so concurrent registrations get unique file names
	auto seqsLock = seqs_->lockCache();
	if (seqs_->containsRecord(uid)) {
		return;
	}
	njh::files::makeDirP(njh::files::MkdirPar(seqsDir_.string()));
	//targets and samples are numbered since the names might not be file safe
	auto seqFnp = njh::files::make_path(seqsDir_, njh::pasteAsStr("seqs_", seqs_->cache_.size(), ".fasta"));
	{
		OutOptions seqOutOpts(seqFnp);
		seqOutOpts.overWriteFile_ = true;
		OutputStream seqOut(seqOutOpts);
		seqOut << fasta;
	}
	seqs_->updateAddCache(uid, SeqIOOptions::genFastaIn(seqFnp, true));
}

Json::Value pmv::sampInfoJson(const table & sampTab, const VecStr & sampNames, bool hasGroupCol, bool hasUmis) {
	const std::set<std::string> sampNamesSet(sampNames.begin(), sampNames.end());
	auto trimmedTab = sampTab.extractByComp("s_Name", [&sampNamesSet](const std::string & str) {
		return njh::in(str, sampNamesSet);
	});
	VecStr visibleColumns{"s_Sample"};
	if (hasGroupCol) {
		visibleColumns.emplace_back("g_GroupName");
	}
	addOtherVec(visibleColumns, VecStr{"h_popUID", "h_SampCnt", "h_SampFrac", "s_ReadCntTotUsed", "s_COI", "c_clusterID", "c_AveragedFrac", "c_ReadCnt"});
	if (hasUmis) {
		addOtherVec(visibleColumns, VecStr{"s_UmiCntTotUsed", "c_UmiCnt"});
	}
	auto ret = tableToJsonByRow(trimmedTab, "s_Name", visibleColumns);
	auto popNames = trimmedTab.getColumn("h_popUID");
	removeDuplicates(popNames);
	njh::sort(popNames);
	ret["popColors"] = njh::json::toJson(genColorsStrsForNamesMultiples(popNames));
	ret["popUIDs"] = njh::json::toJson(popNames);
	return ret;
}

Json::Value pmv::popInfoJson(const table & popTab, const VecStr & popUIDs, const VecStr & excludeFromNum) {
	const std::set<std::string> popUIDsSet(popUIDs.begin(), popUIDs.end());
	auto trimmedTab = popTab.extractByComp("h_popUID", [&popUIDsSet](const std::string & str) {
		return njh::in(str, popUIDsSet);
	});
	return tableToJsonByRow(trimmedTab, "h_popUID", VecStr{}, excludeFromNum);
}

Json::Value pmv::hapIdTabJson(const table & hapIdTab, const VecStr & popUIDs, const VecStr & samples) {
	const std::set<std::string> popUIDsSet(popUIDs.begin(), popUIDs.end());
	if (samples.size() > popUIDs.size()) {
		//more samples than haplotypes, a row per sample so the table doesn't get thousands of columns
		std::vector<uint32_t> hapRows;
		VecStr hapCols;
		for (const auto rowPos : iter::range<uint32_t>(hapIdTab.content_.size())) {
			if (njh::in(hapIdTab.content_[rowPos].front(), popUIDsSet)) {
				hapRows.emplace_back(rowPos);
				hapCols.emplace_back(njh::replaceString(hapIdTab.content_[rowPos].front(), ".", "_"));
			}
		}
		Json::Value ret;
		auto & tab = ret["tab"];
		tab = Json::arrayValue;
		for (const auto & sample : samples) {
			const auto colPos = hapIdTab.getColPos(sample);
			Json::Value row;
			row["sample"] = sample;
			for (const auto hapPos : iter::range(hapRows.size())) {
				row[hapCols[hapPos]] = njh::lexical_cast<double>(hapIdTab.content_[hapRows[hapPos]][colPos]);
			}
			tab.append(row);
		}
		ret["columnNames"] = njh::json::toJson(concatVecs(VecStr{"sample"}, hapCols));
		ret["numericColNames"] = njh::json::toJson(hapCols);
		ret["mainColName"] = "sample";
		ret["initialVisibleColumns"] = Json::arrayValue;
		ret["hideOnStartColNames"] = Json::arrayValue;
		return ret;
	}
	auto trimmedTab = hapIdTab.getColumns(concatVecs(VecStr{"#PopUID"}, samples)).extractByComp("#PopUID", [&popUIDsSet](const std::string & str) {
		return njh::in(str, popUIDsSet);
	});
	return tableToJsonByRow(trimmedTab, "#PopUID");
}

Json::Value pmv::popSeqsJson(const Session & session, const std::string & target, const Json::Value & postData) {
	auto & project = proj(session);
	const auto uid = countUid(session, target);
	registerSeqs(uid, project.popSeqsFasta(target));
	const uint32_t sesUid = postData.isMember("sessionUID") ? postData["sessionUID"].asUInt() : startSeqCacheSession();
	auto popUIDs = njh::json::jsonArrayToSet<std::string>(postData["popUIDs"], [](const Json::Value & val) {return val.asString();});
	//nullptr if the session doesn't exist
	auto seqCache = getSeqCacheSession(sesUid);
	if (nullptr == seqCache) {
		std::cerr << __PRETTY_FUNCTION__ << ": error, sessionUID: " << sesUid
				<< " is not currently in seqsBySession_" << std::endl;
		return Json::Value{};
	}
	//lock the session's cache while editing its records
	auto cacheLock = seqCache->lockCache();
	auto & cache = seqCache->cache_;
	//sessions started before this target was registered won't have it yet
	if (!njh::in(uid, cache)) {
		SeqIOOptions targetOpts = [this, &uid]() {
			auto seqsLock = seqs_->lockCache();
			return seqs_->cache_.at(uid).ioOpts_.opts_;
		}();
		seqCache->updateAddCache(uid, targetOpts);
	}
	auto & record = cache.at(uid);
	record.reload();
	record.toggleSeqs([&popUIDs](const readObject & seq) {
		return njh::in(seq.seqBase_.getStubName(false), popUIDs);
	});
	//viewer doesn't know how to handle empty seqs
	record.ensureNonEmptyReads();
	auto ret = seqCache->getJson(uid);
	ret["sessionUID"] = njh::json::toJson(sesUid);
	return ret;
}

std::vector<std::shared_ptr<restbed::Resource>> pmv::getAllResources() {
	auto ret = super::getAllResources();
	const auto toStrVec = [](const Json::Value & vals) {
		return njh::json::jsonArrayToVec<std::string>(vals, [](const Json::Value & val) {return val.asString();});
	};
	auto seg = [this](const std::string & routeName, const VecStr & parNames) {
		PathSegs built{{rootName_}};
		if (!routeName.empty()) {
			built.emplace_back(UrlPathFactory::PathSeg{routeName});
		}
		for (const auto & par : parNames) {
			built.emplace_back(UrlPathFactory::PathSeg{par, pat_name_});
		}
		return built;
	};
	auto targetOr404 = [this](const Session & session, const std::function<void(const std::string &)> & func) {
		auto target = pathPar(session, "target");
		if (!proj(session).hasTarget(target)) {
			respondNotFound(session, "no such target as " + target);
			return;
		}
		func(target);
	};
	auto subGroupOr404 = [this](const Session & session, const std::function<void(const std::string &, const std::string &, const std::string &)> & func) {
		auto target = pathPar(session, "target");
		auto group = pathPar(session, "groupName");
		auto subGroup = pathPar(session, "subGroupName");
		if (!proj(session).hasSubGroup(target, group, subGroup)) {
			respondNotFound(session, "no such sub group as " + subGroup + " of " + group + " for " + target);
			return;
		}
		func(target, group, subGroup);
	};
	const VecStr groupPopInfoExclude{"p_TotalInputReadCnt", "p_TotalInputUmiCnt", "g_GroupName", "g_hapsFoundOnlyInThisGroup", "p_TotalUniqueHaplotypes", "p_TotalInputClusterCnt",
		"p_TotalPopulationSampCnt", "p_TotalHaplotypes", "p_meanCoi", "p_medianCoi", "p_minCoi", "p_maxCoi"};
	const VecStr popInfoExclude{"p_TotalInputReadCnt", "p_TotalInputUmiCnt", "p_TotalInputClusterCnt", "p_TotalPopulationSampCnt", "p_TotalHaplotypes", "p_meanCoi", "p_medianCoi", "p_minCoi", "p_maxCoi"};

	//top level
	ret.emplace_back(getRoute(seg("", {}), [this](const Session & session) {
		respondPage(session, "mainPage.js");
	}));
	ret.emplace_back(getRoute(seg("projectsNames", {}), [this](const Session & session) {
		Json::Value out;
		out["projects"] = njh::json::toJson(proj(session).targetNames());
		respondJson(session, out);
	}));
	//what fractions can come from and what's being used, set by the pmvCount cookie
	ret.emplace_back(getRoute(seg("countsInfo", {}), [this](const Session & session) {
		Json::Value out;
		out["hasUmis"] = nullptr != umiProject_;
		out["count"] = PmoProject::countName(requestedCount(session));
		out["defaultCount"] = PmoProject::countName(nullptr != umiProject_ ? PmoProject::Count::umis : PmoProject::Count::reads);
		out["cookie"] = countCookie_;
		out["hasReadCountsByStage"] = !stageCounts_->empty();
		respondJson(session, out);
	}));
	//read counts by stage
	ret.emplace_back(getRoute(seg("readCountsPage", {}), [this](const Session & session) {
		respondPage(session, "readCountsPage.js");
	}));
	ret.emplace_back(getRoute(seg("readCountsByStage", {}), [this](const Session & session) {
		respondJson(session, stageCounts_->librariesJson());
	}));
	ret.emplace_back(getRoute(seg("readCountsByStageTarget", {"target"}), [this](const Session & session) {
		auto target = pathPar(session, "target");
		if (!stageCounts_->hasTarget(target)) {
			respondNotFound(session, "no read counts by stage for target " + target);
			return;
		}
		respondJson(session, stageCounts_->targetJson(target));
	}));
	ret.emplace_back(getRoute(seg("readCountsByStageSample", {"sampleName"}), [this](const Session & session) {
		auto sample = pathPar(session, "sampleName");
		if (!stageCounts_->hasLibrarySample(sample)) {
			respondNotFound(session, "no read counts by stage for library sample " + sample);
			return;
		}
		respondJson(session, stageCounts_->sampleJson(sample));
	}));
	ret.emplace_back(getRoute(seg("readCountsByStageDownload", {}), [this](const Session & session) {
		auto body = stageCounts_->tsv();
		auto headers = HeaderFactory::initiatePlainTxtHeader(body);
		headers.emplace("Content-Disposition", "attachment; filename=\"readCountsByStage.tsv\"");
		headers.emplace("Connection", "close");
		session->close(restbed::OK, body, headers);
	}));
	ret.emplace_back(getRoute(seg("pmoHeader", {}), [this](const Session & session) {
		respondJson(session, proj(session).header_);
	}));
	ret.emplace_back(getRoute(seg("targetsInfo", {}), [this](const Session & session) {
		respondJson(session, tableToJsonByRow(proj(session).targetsInfo(), "target"));
	}));
	ret.emplace_back(getRoute(seg("librarySamplesInfo", {}), [this](const Session & session) {
		respondJson(session, tableToJsonByRow(proj(session).librarySamplesInfo(), "library_sample", VecStr{}, VecStr{"specimen", "library_sample"}));
	}));

	//target
	ret.emplace_back(getRoute(seg("mainProjectPage", {"target"}), [this, targetOr404](const Session & session) {
		targetOr404(session, [this, &session](const std::string &) {
			respondPage(session, "mainProjectPage.js");
		});
	}));
	ret.emplace_back(getRoute(seg("projectName", {"target"}), [targetOr404](const Session & session) {
		targetOr404(session, [&session](const std::string & target) {
			Json::Value out;
			out["projectName"] = target;
			respondJson(session, out);
		});
	}));
	ret.emplace_back(getRoute(seg("sampleNames", {"target"}), [this, targetOr404](const Session & session) {
		targetOr404(session, [this, &session](const std::string & target) {
			Json::Value out;
			out["samples"] = njh::json::toJson(proj(session).sampleNames(target));
			respondJson(session, out);
		});
	}));
	ret.emplace_back(getRoute(seg("getGroupNames", {"target"}), [this, targetOr404](const Session & session) {
		targetOr404(session, [this, &session](const std::string & target) {
			Json::Value out;
			out["groups"] = njh::json::toJson(proj(session).groupNames(target));
			respondJson(session, out);
		});
	}));
	ret.emplace_back(postRoute(seg("sampInfo", {"target"}), [this, targetOr404, toStrVec](const Session & session, const Json::Value & post) {
		targetOr404(session, [this, &session, &post, &toStrVec](const std::string & target) {
			respondJson(session, sampInfoJson(proj(session).targetTables(target).sampInfo_, toStrVec(post["sampNames"]), false, proj(session).hasUmis()));
		});
	}));
	ret.emplace_back(postRoute(seg("popInfo", {"target"}), [this, targetOr404, toStrVec, popInfoExclude](const Session & session, const Json::Value & post) {
		targetOr404(session, [this, &session, &post, &toStrVec, &popInfoExclude](const std::string & target) {
			respondJson(session, popInfoJson(proj(session).targetTables(target).popInfo_, toStrVec(post["popUIDs"]), popInfoExclude));
		});
	}));
	ret.emplace_back(postRoute(seg("hapIdTable", {"target"}), [this, targetOr404, toStrVec](const Session & session, const Json::Value & post) {
		targetOr404(session, [this, &session, &post, &toStrVec](const std::string & target) {
			respondJson(session, hapIdTabJson(proj(session).targetTables(target).hapIdTab_, toStrVec(post["popUIDs"]), toStrVec(post["samples"])));
		});
	}));
	ret.emplace_back(postRoute(seg("popSeqData", {"target"}), [this, targetOr404](const Session & session, const Json::Value & post) {
		targetOr404(session, [this, &session, &post](const std::string & target) {
			respondJson(session, popSeqsJson(session, target, post));
		});
	}));

	//one sample across all targets
	ret.emplace_back(getRoute(seg("librarySampleNames", {}), [this](const Session & session) {
		Json::Value out;
		out["samples"] = njh::json::toJson(proj(session).librarySampleNames());
		respondJson(session, out);
	}));
	ret.emplace_back(getRoute(seg("sampleAcrossTargetsPage", {"sampleName"}), [this](const Session & session) {
		auto sample = pathPar(session, "sampleName");
		if (!proj(session).hasLibrarySample(sample)) {
			respondNotFound(session, "no such library sample as " + sample);
			return;
		}
		respondPage(session, "sampleAcrossTargetsPage.js");
	}));
	ret.emplace_back(getRoute(seg("sampleAcrossTargets", {"sampleName"}), [this](const Session & session) {
		auto sample = pathPar(session, "sampleName");
		if (!proj(session).hasLibrarySample(sample)) {
			respondNotFound(session, "no such library sample as " + sample);
			return;
		}
		auto calls = proj(session).sampleAcrossTargets(sample);
		VecStr visibleColumns{"p_name", "h_popUID", "c_clusterID", "c_AveragedFrac", "c_ReadCnt", "s_COI", "h_SampCnt", "h_SampFrac"};
		if (proj(session).hasUmis()) {
			visibleColumns.insert(visibleColumns.begin() + 5, "c_UmiCnt");
		}
		auto out = tableToJsonByRow(calls, "p_name", visibleColumns);
		//colored by rank within a target so the major haplotype is the same color in every target
		auto ranks = calls.getColumn("c_clusterID");
		removeDuplicates(ranks);
		njh::sort(ranks);
		out["popColors"] = njh::json::toJson(genColorsStrsForNamesMultiples(ranks));
		out["popUIDs"] = njh::json::toJson(ranks);
		out["targetsNotDetected"] = njh::json::toJson(proj(session).targetsNotDetected(sample));
		out["targetCount"] = njh::json::toJson(static_cast<uint32_t>(proj(session).targetNames().size()));
		for (const auto & field : proj(session).sampleMeta(sample)) {
			out["meta"][field.first] = field.second;
		}
		respondJson(session, out);
	}));
	ret.emplace_back(getRoute(seg("sampleAcrossTargetsSeqs", {"sampleName"}), [this](const Session & session) {
		auto sample = pathPar(session, "sampleName");
		if (!proj(session).hasLibrarySample(sample) || proj(session).targetsNotDetected(sample).size() == proj(session).targetNames().size()) {
			respondNotFound(session, "no haplotypes for " + sample);
			return;
		}
		auto uid = countUid(session, "pmoAllTargets_" + sample);
		registerSeqs(uid, proj(session).sampleAcrossTargetsFasta(sample));
		auto sesUid = startSeqCacheSession();
		auto out = getSeqCacheSession(sesUid)->getJson(uid);
		out["sessionUID"] = njh::json::toJson(sesUid);
		respondJson(session, out);
	}));

	//haplotype rainbow of all samples or of a sub group across all targets
	ret.emplace_back(getRoute(seg("metaGroups", {}), [this](const Session & session) {
		Json::Value out;
		out["groups"] = Json::objectValue;
		for (const auto & group : proj(session).metaGroupNames()) {
			out["groups"][group] = njh::json::toJson(proj(session).metaSubGroupNames(group));
		}
		respondJson(session, out);
	}));
	ret.emplace_back(getRoute(seg("haplotypeRainbowPage", {}), [this](const Session & session) {
		respondPage(session, "haplotypeRainbowPage.js");
	}));
	ret.emplace_back(getRoute(seg("haplotypeRainbow", {}), [this](const Session & session) {
		respondJson(session, proj(session).haplotypeRainbow());
	}));
	auto metaSubGroupOr404 = [this](const Session & session, const std::function<void(const std::string &, const std::string &)> & func) {
		auto group = pathPar(session, "groupName");
		auto subGroup = pathPar(session, "subGroupName");
		if (!proj(session).hasMetaSubGroup(group, subGroup)) {
			respondNotFound(session, "no such sub group as " + subGroup + " of " + group);
			return;
		}
		func(group, subGroup);
	};
	ret.emplace_back(getRoute(seg("haplotypeRainbowPage", {"groupName", "subGroupName"}), [this, metaSubGroupOr404](const Session & session) {
		metaSubGroupOr404(session, [this, &session](const std::string &, const std::string &) {
			respondPage(session, "haplotypeRainbowPage.js");
		});
	}));
	ret.emplace_back(getRoute(seg("haplotypeRainbow", {"groupName", "subGroupName"}), [this, metaSubGroupOr404](const Session & session) {
		metaSubGroupOr404(session, [this, &session](const std::string & group, const std::string & subGroup) {
			respondJson(session, proj(session).haplotypeRainbow(group, subGroup));
		});
	}));
	//a chosen set of samples and targets, posted as {"samples":[...], "targets":[...]}
	ret.emplace_back(postRoute(seg("haplotypeRainbowSelected", {}), [this, toStrVec](const Session & session, const Json::Value & post) {
		respondJson(session, proj(session).haplotypeRainbowFor(toStrVec(post["samples"]), toStrVec(post["targets"])));
	}));
	ret.emplace_back(postRoute(seg("aminoAcidChangesSelected", {}), [this, toStrVec](const Session & session, const Json::Value & post) {
		respondJson(session, tableToJsonByRow(proj(session).aminoAcidChangesFor(toStrVec(post["samples"]), toStrVec(post["targets"])), "AA_Change"));
	}));
	//the sampleAminoAcids table searched, sorted and paged on the server, posted as the table (see sampleAminoAcidsFor()) plus a TableQuery
	const auto sampleAminoAcidNumericCols = [this](const Session & session) {
		VecStr ret{"reference_AA_pos", "reads", "within_sample_freq"};
		if (proj(session).hasUmis()) {
			ret.insert(ret.begin() + 2, "umis");
		}
		return ret;
	};
	ret.emplace_back(postRoute(seg("sampleAminoAcidsPage", {}), [this, sampleAminoAcidNumericCols](const Session & session, const Json::Value & post) {
		auto tab = sampleAminoAcidsFor(session, post);
		if (nullptr == tab) {
			respondNotFound(session, "no such sub group as " + post.get("subGroup", "").asString() + " of " + post.get("group", "").asString());
			return;
		}
		auto out = TableQuery::fromJson(post).page(*tab, sampleAminoAcidNumericCols(session));
		out["columnNames"] = njh::json::toJson(tab->columnNames_);
		out["numericColNames"] = njh::json::toJson(sampleAminoAcidNumericCols(session));
		respondJson(session, out);
	}));
	//the samples in the matching rows
	ret.emplace_back(postRoute(seg("sampleAminoAcidsSamples", {}), [this, sampleAminoAcidNumericCols](const Session & session, const Json::Value & post) {
		auto tab = sampleAminoAcidsFor(session, post);
		if (nullptr == tab) {
			respondNotFound(session, "no such sub group as " + post.get("subGroup", "").asString() + " of " + post.get("group", "").asString());
			return;
		}
		Json::Value out;
		out["samples"] = njh::json::toJson(TableQuery::fromJson(post).uniqueValues(*tab, sampleAminoAcidNumericCols(session), "sample"));
		respondJson(session, out);
	}));
	//the matching rows as tab delimited text
	ret.emplace_back(postRoute(seg("sampleAminoAcidsDownload", {}), [this, sampleAminoAcidNumericCols](const Session & session, const Json::Value & post) {
		auto tab = sampleAminoAcidsFor(session, post);
		if (nullptr == tab) {
			respondNotFound(session, "no such sub group as " + post.get("subGroup", "").asString() + " of " + post.get("group", "").asString());
			return;
		}
		auto body = TableQuery::fromJson(post).tsv(*tab, sampleAminoAcidNumericCols(session));
		auto headers = HeaderFactory::initiatePlainTxtHeader(body);
		headers.emplace("Connection", "close");
		session->close(restbed::OK, body, headers);
	}));
	//between sample distances and clustering on them for a chosen set of samples and targets, posted as
	//{"samples":[...], "targets":[...], "measure":"ccc|rmse|jaccard", "cutOff":0.95, "minNeighbors":5, "minLociCoverage":0.9}
	const auto sampleDistancePars = [this](const Json::Value & post) {
		HapsSampleClustering::Pars pars;
		pars.measure_ = HapsSampleClustering::measureFromName(post.get("measure", "ccc").asString());
		pars.cutOff_ = post.get("cutOff", pars.cutOff_).asDouble();
		pars.minNeighbors_ = post.get("minNeighbors", pars.minNeighbors_).asUInt();
		pars.minLociCoverage_ = post.get("minLociCoverage", pars.minLociCoverage_).asDouble();
		pars.numThreads_ = numThreads_;
		return pars;
	};
	ret.emplace_back(postRoute(seg("sampleDistances", {}), [this, toStrVec, sampleDistancePars](const Session & session, const Json::Value & post) {
		Json::Value out;
		try {
			const auto pars = sampleDistancePars(post);
			auto results = proj(session).sampleDistances(toStrVec(post["samples"]), toStrVec(post["targets"]), pars, maxSampleDistancePairsShown_);
			out["samplesWithoutData"] = njh::json::toJson(results.samplesWithoutData_);
			if (!results.error_.empty()) {
				out["error"] = results.error_;
			} else {
				out["measure"] = HapsSampleClustering::measureName(pars.measure_);
				out["cutOff"] = pars.cutOff_;
				out["minNeighbors"] = pars.minNeighbors_;
				out["minLociCoverage"] = pars.minLociCoverage_;
				out["targetCount"] = results.targetCount_;
				out["groupCount"] = results.groupCount_;
				out["pairCount"] = Json::UInt64(results.pairCount_);
				out["sharingPairCount"] = Json::UInt64(results.sharingPairCount_);
				out["maxPairsShown"] = Json::UInt64(maxSampleDistancePairsShown_);
				out["samples"] = tableToJsonByRow(results.samples_, "sample", VecStr{}, VecStr{"distance_group"});
				out["groups"] = tableToJsonByRow(results.groups_, "group", VecStr{}, VecStr{"group"});
				out["pairs"] = results.pairs_;
				out["order"] = njh::json::toJson(results.order_);
				out["groupBySample"] = njh::json::toJson(results.groupBySample_);
			}
		} catch (const std::exception & e) {
			out["error"] = e.what();
		}
		respondJson(session, out);
	}));
	//every pair as a tab delimited table, same post as sampleDistances
	ret.emplace_back(postRoute(seg("sampleDistancePairs", {}), [this, toStrVec, sampleDistancePars](const Session & session, const Json::Value & post) {
		std::string body;
		try {
			body = proj(session).sampleDistancePairs(toStrVec(post["samples"]), toStrVec(post["targets"]), sampleDistancePars(post));
		} catch (const std::exception & e) {
			std::cerr << e.what() << std::endl;
		}
		auto headers = HeaderFactory::initiatePlainTxtHeader(body);
		headers.emplace("Connection", "close");
		session->close(restbed::OK, body, headers);
	}));
	ret.emplace_back(getRoute(seg("aminoAcidChanges", {}), [this](const Session & session) {
		respondJson(session, tableToJsonByRow(proj(session).aminoAcidChanges(), "AA_Change"));
	}));
	ret.emplace_back(getRoute(seg("aminoAcidChanges", {"groupName", "subGroupName"}), [this, metaSubGroupOr404](const Session & session) {
		metaSubGroupOr404(session, [this, &session](const std::string & group, const std::string & subGroup) {
			respondJson(session, tableToJsonByRow(proj(session).aminoAcidChanges(group, subGroup), "AA_Change"));
		});
	}));
	//sample
	ret.emplace_back(getRoute(seg("sampleMainPage", {"target", "sampleName"}), [this](const Session & session) {
		auto target = pathPar(session, "target");
		auto sample = pathPar(session, "sampleName");
		if (!proj(session).hasSample(target, sample)) {
			respondNotFound(session, "no such sample as " + sample + " for " + target);
			return;
		}
		respondPage(session, "sampleMainPage.js");
	}));
	ret.emplace_back(postRoute(seg("sampSeqData", {"target"}), [this, targetOr404](const Session & session, const Json::Value & post) {
		targetOr404(session, [this, &session, &post](const std::string & target) {
			auto sample = post["sampleName"].asString();
			if (!proj(session).hasSample(target, sample)) {
				respondNotFound(session, "no such sample as " + sample + " for " + target);
				return;
			}
			auto uid = countUid(session, target + "_" + sample);
			registerSeqs(uid, proj(session).sampleSeqsFasta(target, sample));
			auto sesUid = startSeqCacheSession();
			auto out = getSeqCacheSession(sesUid)->getJson(uid);
			out["sessionUID"] = njh::json::toJson(sesUid);
			respondJson(session, out);
		});
	}));

	//group
	ret.emplace_back(getRoute(seg("groupInfoPage", {"target", "groupName"}), [this](const Session & session) {
		auto target = pathPar(session, "target");
		auto group = pathPar(session, "groupName");
		if (!proj(session).hasGroup(target, group)) {
			respondNotFound(session, "no such group as " + group + " for " + target);
			return;
		}
		respondPage(session, "groupInfoPage.js");
	}));
	ret.emplace_back(getRoute(seg("groupsPopInfos", {"target", "groupName"}), [this](const Session & session) {
		auto target = pathPar(session, "target");
		auto group = pathPar(session, "groupName");
		if (!proj(session).hasGroup(target, group)) {
			respondNotFound(session, "no such group as " + group + " for " + target);
			return;
		}
		Json::Value out;
		out["groupNames"] = njh::json::toJson(proj(session).subGroupNames(target, group));
		out["popInfo"] = tableToJsonByRow(proj(session).groupInfo(target, group), "g_GroupName", VecStr{});
		respondJson(session, out);
	}));

	//sub group
	const VecStr subGroupPars{"target", "groupName", "subGroupName"};
	ret.emplace_back(getRoute(seg("groupMainPage", subGroupPars), [this, subGroupOr404](const Session & session) {
		subGroupOr404(session, [this, &session](const std::string &, const std::string &, const std::string &) {
			respondPage(session, "groupMainPage.js");
		});
	}));
	ret.emplace_back(getRoute(seg("groupSampleNames", subGroupPars), [this, subGroupOr404](const Session & session) {
		subGroupOr404(session, [this, &session](const std::string & target, const std::string & group, const std::string & subGroup) {
			Json::Value out;
			out["groupSamples"] = njh::json::toJson(proj(session).subGroupSampleNames(target, group, subGroup));
			respondJson(session, out);
		});
	}));
	ret.emplace_back(postRoute(seg("groupSampInfo", subGroupPars), [this, subGroupOr404, toStrVec](const Session & session, const Json::Value & post) {
		subGroupOr404(session, [this, &session, &post, &toStrVec](const std::string & target, const std::string & group, const std::string & subGroup) {
			respondJson(session, sampInfoJson(proj(session).subGroupTables(target, group, subGroup).sampInfo_, toStrVec(post["sampNames"]), true, proj(session).hasUmis()));
		});
	}));
	ret.emplace_back(postRoute(seg("groupPopInfo", subGroupPars), [this, subGroupOr404, toStrVec, groupPopInfoExclude](const Session & session, const Json::Value & post) {
		subGroupOr404(session, [this, &session, &post, &toStrVec, &groupPopInfoExclude](const std::string & target, const std::string & group, const std::string & subGroup) {
			respondJson(session, popInfoJson(proj(session).subGroupTables(target, group, subGroup).popInfo_, toStrVec(post["popUIDs"]), groupPopInfoExclude));
		});
	}));
	ret.emplace_back(postRoute(seg("groupHapIdTable", subGroupPars), [this, subGroupOr404, toStrVec](const Session & session, const Json::Value & post) {
		subGroupOr404(session, [this, &session, &post, &toStrVec](const std::string & target, const std::string & group, const std::string & subGroup) {
			respondJson(session, hapIdTabJson(proj(session).subGroupTables(target, group, subGroup).hapIdTab_, toStrVec(post["popUIDs"]), toStrVec(post["samples"])));
		});
	}));
	ret.emplace_back(postRoute(seg("groupPopSeqData", subGroupPars), [this, subGroupOr404](const Session & session, const Json::Value & post) {
		subGroupOr404(session, [this, &session, &post](const std::string & target, const std::string &, const std::string &) {
			respondJson(session, popSeqsJson(session, target, post));
		});
	}));
	return ret;
}

}  // namespace njhseq
