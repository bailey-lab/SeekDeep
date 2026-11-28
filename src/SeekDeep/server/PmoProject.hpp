#pragma once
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
#include <njhseq/common.h>
#include <njhseq/objects/dataContainers/tables/table.hpp>
#include <njhseq/IO/OutputStream.hpp>
#include <njhseq/PopulationGenetics/HapsSampleClustering.hpp>
#include <mutex>

namespace njhseq {

namespace pmo {
class PortableMicrohaplotypeObject;
}  // namespace pmo

/**@brief The data of a PMO arranged per target for serving, the tables use the same column names as the processClusters tables
 *
 * Within sample fractions and everything derived from them (population fractions, the rainbow, sample distances, amino acid frequencies)
 * come from one count, reads or UMIs. When every detected haplotype has UMIs the tables also get UMI columns next to the read ones,
 * c_ReadCnt, s_ReadCntTotUsed, h_ReadCnt, h_ReadFrac, c_ReadFrac and p_TotalInputReadCnt are always reads.
 */
class PmoProject {
public:
	/**@brief What within sample fractions are calculated from
	 *
	 */
	enum class Count {
		reads,
		umis
	};
	[[nodiscard]] static std::string countName(Count count);
	/**@brief The tables for a set of samples within a target, population columns are calculated from just those samples
	 *
	 */
	struct TargetTables {
		table sampInfo_;
		table popInfo_;
		table hapIdTab_;
	};

	/**@brief Read and validate a PMO file
	 *
	 * @param pmoFnp the PMO file, can be gzipped
	 */
	explicit PmoProject(const bfs::path & pmoFnp);

	/**@brief Arrange an already read PMO
	 *
	 * @param pmoObj the PMO
	 * @param count what fractions come from, umis throws unless hasUmis(pmoObj)
	 */
	PmoProject(const pmo::PortableMicrohaplotypeObject & pmoObj, Count count);

	/**@brief Whether every detected haplotype has a UMI count (and there's at least one)
	 *
	 */
	[[nodiscard]] static bool hasUmis(const pmo::PortableMicrohaplotypeObject & pmoObj);

	[[nodiscard]] bool hasUmis() const;
	[[nodiscard]] Count count() const;
	[[nodiscard]] std::string countName() const;

	[[nodiscard]] VecStr targetNames() const;
	[[nodiscard]] bool hasTarget(const std::string & target) const;

	/**@brief Library samples with haplotypes detected for this target, sorted
	 *
	 */
	[[nodiscard]] VecStr sampleNames(const std::string & target) const;
	[[nodiscard]] bool hasSample(const std::string & target, const std::string & sample) const;

	/**@brief Meta fields that split this target's samples into groups
	 *
	 */
	[[nodiscard]] VecStr groupNames(const std::string & target) const;
	[[nodiscard]] bool hasGroup(const std::string & target, const std::string & group) const;
	[[nodiscard]] VecStr subGroupNames(const std::string & target, const std::string & group) const;
	[[nodiscard]] bool hasSubGroup(const std::string & target, const std::string & group, const std::string & subGroup) const;
	[[nodiscard]] VecStr subGroupSampleNames(const std::string & target, const std::string & group, const std::string & subGroup) const;

	const TargetTables & targetTables(const std::string & target);
	const TargetTables & subGroupTables(const std::string & target, const std::string & group, const std::string & subGroup);
	const table & groupInfo(const std::string & target, const std::string & group);

	/**@brief One row per target with its primers and a summary of what was detected
	 *
	 * There's a gene_name column after the target when any target in the PMO has one, NA for those without.
	 */
	[[nodiscard]] table targetsInfo();

	/**@brief One row per library sample, including those with nothing detected, with its meta
	 *
	 */
	[[nodiscard]] table librarySamplesInfo() const;

	/**@brief The haplotypes of a target as fasta, names are the haplotype name with its average fraction
	 *
	 */
	[[nodiscard]] std::string popSeqsFasta(const std::string & target);

	/**@brief The haplotypes of a sample in a target as fasta, names are the sample and cluster position with its fraction
	 *
	 */
	[[nodiscard]] std::string sampleSeqsFasta(const std::string & target, const std::string & sample) const;

	[[nodiscard]] VecStr librarySampleNames() const;
	[[nodiscard]] bool hasLibrarySample(const std::string & sample) const;

	/**@brief One sample across all targets, one row per haplotype with how common it is in that target's population
	 *
	 */
	[[nodiscard]] table sampleAcrossTargets(const std::string & sample);

	/**@brief The targets a sample has no haplotypes for
	 *
	 */
	[[nodiscard]] VecStr targetsNotDetected(const std::string & sample) const;

	/**@brief The fields of the specimen for a library sample, including its name
	 *
	 */
	[[nodiscard]] std::map<std::string, std::string> sampleMeta(const std::string & sample) const;

	/**@brief The haplotypes of a sample across all targets as fasta, names are the target and cluster position with its fraction
	 *
	 */
	[[nodiscard]] std::string sampleAcrossTargetsFasta(const std::string & sample) const;

	/**@brief Meta fields that split the library samples into groups, the same fields as groupNames() but across all targets
	 *
	 */
	[[nodiscard]] VecStr metaGroupNames() const;
	[[nodiscard]] VecStr metaSubGroupNames(const std::string & group) const;
	[[nodiscard]] bool hasMetaSubGroup(const std::string & group, const std::string & subGroup) const;
	[[nodiscard]] VecStr metaSubGroupSampleNames(const std::string & group, const std::string & subGroup) const;

	/**@brief The data for a haplotype rainbow of a set of samples across all targets
	 *
	 * Haplotypes are ranked within each target by how many of the samples have them, rank 0 being the most common.
	 * calls is flattened into groups of four: sample position, target position, haplotype rank, count (reads or UMIs, named by countName).
	 * Samples with nothing detected in any target are listed in samplesWithoutData instead of samples.
	 *
	 * @param group the meta field to take samples from, empty for all library samples
	 * @param subGroup the value of that field
	 * @return the rainbow data, computed once per sub group
	 */
	const Json::Value & haplotypeRainbow(const std::string & group = "", const std::string & subGroup = "");

	/**@brief Whether any haplotype has amino acid calls (associated_protein_variants)
	 *
	 */
	[[nodiscard]] bool hasAminoAcidCalls() const;

	/**@brief Every amino acid seen at each typed protein position in a set of samples, calculated like AAChangesInfo from variantCallOnSeqAndProtein
	 *
	 * Like combining the per target vcfs, a position uses the target typed in the most of these samples, samples without it use the target with the most reads for them.
	 * AlleleCount and AlleleTotal count sample haplotypes, AlleleFrequency is the mean over the samples typed at the position of the amino acid's within sample read fraction,
	 * SampleCount is the samples with the amino acid and SamplePrevalence is that over SampleTotal, the samples typed at the position.
	 * Every position has a row for the reference amino acid even when no sample has it.
	 * There's a Gene column with the alternative gene names when any variant has one.
	 *
	 * @param group the meta field to take samples from, empty for all library samples
	 * @param subGroup the value of that field
	 * @return the table, computed once per sub group
	 */
	const table & aminoAcidChanges(const std::string & group = "", const std::string & subGroup = "");

	/**@brief The amino acids each sample has at each typed protein position, like AAChangesInfo from variantCallOnSeqAndProtein but only the amino acids the sample has
	 *
	 * Uses the same target per sample and position as aminoAcidChanges(). reads is the sample's reads for the amino acid,
	 * within_sample_freq is that over the sample's reads at the position (split by haplotypes when there are no reads).
	 * Rows go by sample, then position, then the reference first and the rest by frequency.
	 * There's a Gene column with the alternative gene names when any variant has one.
	 *
	 * @param group the meta field to take samples from, empty for all library samples
	 * @param subGroup the value of that field
	 * @return the table, computed once per sub group along with aminoAcidChanges()
	 */
	const table & sampleAminoAcids(const std::string & group = "", const std::string & subGroup = "");

	/**@brief haplotypeRainbow() for a chosen set of samples and targets, not cached
	 *
	 * @param samples library samples to include, kept in the project's sample order, unknown names are skipped
	 * @param targets targets to include, unknown names are skipped
	 */
	[[nodiscard]] Json::Value haplotypeRainbowFor(const VecStr & samples, const VecStr & targets) const;

	/**@brief aminoAcidChanges() for a chosen set of samples and targets, only positions in those targets, not cached
	 *
	 * @param samples library samples to include, unknown names are skipped
	 * @param targets targets to include, unknown names are skipped
	 */
	[[nodiscard]] table aminoAcidChangesFor(const VecStr & samples, const VecStr & targets) const;

	/**@brief sampleAminoAcids() for a chosen set of samples and targets, only positions in those targets, not cached
	 *
	 * @param samples library samples to include, kept in the project's sample order, unknown names are skipped
	 * @param targets targets to include, unknown names are skipped
	 */
	[[nodiscard]] table sampleAminoAcidsFor(const VecStr & samples, const VecStr & targets) const;

	static constexpr uint32_t maxSampleDistanceSamples = 3000; /**< the most samples sampleDistances() takes*/

	/**@brief Between sample CCC, RMSE and Jaccard on shared targets and DBSCAN clustering on one of them, for a chosen set of samples and targets, not cached
	 *
	 * Within sample frequencies are reads over the sample's reads for the target, split evenly when there are none.
	 * Groups are numbered by size, largest first, and samples that aren't clustered are nogroup or low_coverage.
	 *
	 */
	struct SampleDistances {
		std::string error_; /**< set instead of the results when they can't be calculated*/
		VecStr samplesWithoutData_; /**< chosen samples with nothing detected in the chosen targets*/
		uint32_t targetCount_{0}; /**< chosen targets with data in any chosen sample*/
		uint32_t groupCount_{0};
		uint64_t pairCount_{0}; /**< all pairs of samples with data*/
		uint64_t sharingPairCount_{0}; /**< pairs sharing at least one target*/
		table samples_; /**< sample, distance_group, targets_typed, loci_coverage then the meta fields*/
		table groups_; /**< per group stats of the pairs within it*/
		Json::Value pairs_; /**< the closest pairs, up to the max asked for, in the tableToJsonByRow layout; pairs sharing no targets are left out*/
		VecStr order_; /**< samples by group, largest first, then nogroup and low_coverage, average linkage order within each*/
		VecStr groupBySample_; /**< distance_group in order_*/
	};

	/**@brief sampleDistances() results
	 *
	 * @param samples library samples to include, unknown names are skipped
	 * @param targets targets to include, unknown names are skipped
	 * @param pars the measure, cut off and DBSCAN settings
	 * @param maxPairs the most pairs to put in pairs_
	 */
	[[nodiscard]] SampleDistances sampleDistances(const VecStr & samples, const VecStr & targets, const HapsSampleClustering::Pars & pars, uint64_t maxPairs) const;

	/**@brief every pair from sampleDistances() as a tab delimited table, NA for the measures of pairs sharing no targets
	 *
	 * @return empty when they can't be calculated
	 */
	[[nodiscard]] std::string sampleDistancePairs(const VecStr & samples, const VecStr & targets, const HapsSampleClustering::Pars & pars) const;

	Json::Value header_; /**< the pmo_header of the file */

private:
	struct DetectedHap {
		uint32_t hapId_;
		uint32_t count_; /**< reads_ or umis_, what fractions come from*/
		uint32_t reads_;
		uint32_t umis_; /**< 0 without UMIs*/
	};
	Count count_{Count::reads};
	bool hasUmis_{false};
	struct AminoAcidCall {
		std::string transcript_;
		std::string gene_;
		std::string geneName_; /**< alternative_gene_name, empty without one*/
		uint32_t pos_; /**< 1-based*/
		std::string refAA_;
		std::string aa_;
	};
	struct Target {
		std::string name_;
		std::string forwardPrimer_;
		std::string reversePrimer_;
		std::string geneName_; /**< target_info gene_name, empty without one*/
		bool fakePrimers_{false};
		VecStr hapNames_;
		VecStr hapSeqs_;
		std::vector<std::vector<AminoAcidCall>> hapAminoAcids_; /**< by haplotype id*/
		std::map<std::string, std::vector<DetectedHap>> detected_; /**< by sample, most reads first*/
	};
	bool hasAminoAcidCalls_{false};
	bool hasGeneNames_{false};
	bool hasTargetGeneNames_{false};

	std::map<std::string, Target> targets_;
	VecStr librarySamples_;
	std::map<std::string, std::string> specimenNames_;
	std::map<std::string, std::map<std::string, std::string>> meta_; /**< by sample then by field*/
	VecStr metaGroups_;

	std::mutex tablesMut_;
	std::map<std::string, TargetTables> tablesByTarget_;
	std::map<std::string, std::map<std::string, std::map<std::string, TargetTables>>> tablesBySubGroup_;
	std::map<std::string, std::map<std::string, table>> groupInfoByTarget_;
	std::map<std::pair<std::string, std::string>, Json::Value> rainbows_; /**< by group and sub group*/
	struct AminoAcidTables {
		table changes_; /**< aminoAcidChanges()*/
		table samples_; /**< sampleAminoAcids()*/
	};
	std::map<std::pair<std::string, std::string>, AminoAcidTables> aminoAcidTables_; /**< by group and sub group*/
	const AminoAcidTables & aminoAcidTables(const std::string & group, const std::string & subGroup);

	//targets limits to those targets, empty for all
	[[nodiscard]] Json::Value genHaplotypeRainbow(const VecStr & samples, const std::set<std::string> & targets = {}) const;
	[[nodiscard]] AminoAcidTables genAminoAcidTables(const VecStr & samples, const std::set<std::string> & targets = {}) const;
	//the known library samples among samples in the project's order, and the known targets among targets
	[[nodiscard]] VecStr knownLibrarySamples(const VecStr & samples) const;
	[[nodiscard]] std::set<std::string> knownTargets(const VecStr & targets) const;

	struct SampleDistanceCalcs {
		std::string error_;
		VecStr samplesWithoutData_;
		std::unique_ptr<HapsEncodedMatrix> haps_;
		std::unique_ptr<HapsSampleClustering::Measures> measures_;
	};
	//the encoded haplotypes and measures for the chosen samples and targets, error_ set when there are too few or too many samples
	[[nodiscard]] SampleDistanceCalcs calcSampleDistances(const VecStr & samples, const VecStr & targets, const HapsSampleClustering::Pars & pars) const;

	[[nodiscard]] std::string metaValue(const std::string & sample, const std::string & group) const;
	[[nodiscard]] TargetTables genTables(const Target & target, const VecStr & samples) const;

	//the population summary columns of popInfo_ (p_TotalInputReadCnt, p_TotalHaplotypes, p_ExpectedHeterozygosity and the COI stats) without building the tables
	struct PopSummary {
		uint64_t totalReads_{0};
		uint64_t totalUmis_{0};
		uint64_t totalClusters_{0};
		uint32_t haplotypes_{0};
		double he_{0};
		double coiMean_{0};
		double coiMedian_{0};
		uint32_t coiMin_{0};
		uint32_t coiMax_{0};
	};
	[[nodiscard]] PopSummary genPopSummary(const Target & target, const VecStr & samples) const;
	void computeGroup(const std::string & target, const std::string & group);
};

/**@brief The read_counts_by_stage of a PMO, the reads (and other counts) left after each stage of the pipeline for each library sample and target
 *
 * Works with any stage names. Stages are kept in pipeline order, merged from the order they're listed in for each target.
 * Numeric fields on a stage other than reads (e.g. umis, excluded_chimeras_reads) are kept as extra fields.
 */
class PmoStageCounts {
public:
	explicit PmoStageCounts(const pmo::PortableMicrohaplotypeObject & pmoObj);

	[[nodiscard]] bool empty() const;
	[[nodiscard]] bool hasLibrarySample(const std::string & sample) const;
	[[nodiscard]] bool hasTarget(const std::string & target) const;

	/**@brief Every library sample, its total_raw_count and its counts at each stage summed over its targets
	 *
	 * The layout is {"stages":[], "extraFields":[], "targetNames":[], "rows":[{"name", "totalRaw", "targets", "reads":[], "extras":{field:[]}}]},
	 * reads and each extras array go by stage with null for stages without counts, totalRaw is null when it's NA,
	 * targetNames are the targets with counts, including those without detected haplotypes.
	 */
	[[nodiscard]] Json::Value librariesJson() const;

	/**@brief The library samples with counts for a target, rows like librariesJson() but only that target's counts
	 *
	 */
	[[nodiscard]] Json::Value targetJson(const std::string & target) const;

	/**@brief The targets with counts for a library sample, rows like librariesJson() by target, totalRaw is the library's
	 *
	 */
	[[nodiscard]] Json::Value sampleJson(const std::string & sample) const;

	/**@brief Every count as a tab delimited table, a row per library sample, target and stage
	 *
	 */
	[[nodiscard]] std::string tsv() const;

private:
	struct StageCount {
		uint32_t stage_; /**< position in stages_*/
		double reads_;
		std::map<uint32_t, double> extras_; /**< by position in extraFields_*/
	};
	struct Library {
		std::optional<uint64_t> totalRaw_; /**< empty when NA*/
		std::map<std::string, std::vector<StageCount>> targets_;
	};
	VecStr stages_;
	VecStr extraFields_;
	std::map<std::string, Library> libraries_;
	std::set<std::string> targets_;

	//a row of the json, the counts summed over the given stage counts
	[[nodiscard]] Json::Value genRow(const std::string & name, const std::optional<uint64_t> & totalRaw, const std::vector<const std::vector<StageCount> *> & counts) const;
	[[nodiscard]] Json::Value genJson() const;
};

}  // namespace njhseq
