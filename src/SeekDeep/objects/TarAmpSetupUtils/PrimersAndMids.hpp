#pragma once

/*
 * PrimersAndMids.hpp
 *
 *  Created on: Nov 27, 2016
 *      Author: nick
 */
//
// SeekDeep - A library for analyzing amplicon sequence data
// Copyright (C) 2012-2019 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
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

#include <njhseq/seqToolsUtils/determinators/MidDeterminator.hpp>
#include <njhseq/seqToolsUtils/determinators/PrimerDeterminator.hpp>
#include <njhseq/readVectorManipulation/readVectorHelpers/readChecker.hpp>

#include "SeekDeep/objects/IlluminaUtils/PairedReadProcessor.hpp"

namespace njhseq {

class PrimersAndMids {
public:

	struct InitPars{
		InitPars(){
			mPars_.allowableErrors_ = 1;
		}
		bfs::path idFile_;

		bfs::path lenCutOffFilename_ = "";

	  bfs::path comparisonSeqFnp_ = "";
	  uint32_t compKmerLen_ = 5;
	  double compKmerSimCutOff_ = 0.50;

	  MidDeterminator::MidDeterminePars mPars_;

	  bfs::path overlapStatusFnp_ = "";
	  bool noOverlapProcessForNoOverlapStatusTargets_ = false;

	};

	class Target {
	public:
		class lenCutOffs {
		public:
			lenCutOffs(uint32_t minLen, uint32_t maxLen, bool mark = true);
			ReadCheckerLenAbove minLenChecker_;
			ReadCheckerLenBelow maxLenChecker_;
		};
		Target(const std::string & name, const std::string & forPrimer, const std::string & revPrimer);

		PrimerDeterminator::primerInfo info_;
		std::vector<seqInfo> refs_;
		std::vector<kmerInfo> refKInfos_;

		std::shared_ptr<lenCutOffs> lenCuts_;

		void addLenCutOff(uint32_t minLen, uint32_t maxLen, bool mark = true);

		void addSingleRef(const seqInfo & ref);
		void addMultileRef(const std::vector<seqInfo> & refs);

		void setRefKInfos(uint32_t klen, bool setRevComp);

		std::vector<PairedReadProcessor::ReadPairOverLapStatus> overlapStatuses_ {PairedReadProcessor::ReadPairOverLapStatus::NONE};

	};

	explicit PrimersAndMids(const bfs::path & idFileFnp);
	explicit PrimersAndMids(const std::map<std::string, Target> & targets);


	void checkIfMIdsOrPrimersReadInThrow(const std::string & funcName) const;

	const bfs::path idFile_;

	std::map<std::string, Target> targets_;
	std::map<std::string, MidDeterminator::MID> mids_;

  std::unordered_map<std::string, std::unordered_set<uint64_t>> allKmersPerTarget_;//!<all kmers found within a target, kmers can be shared between targets
  std::unordered_map<std::string, std::unordered_set<uint64_t>> uniqueKmersToTargetPerTarget_;//!<kmers that are found only within a target and not shared with any other target, derived from allKmersPerTarget_


	std::unique_ptr<MidDeterminator> mDeterminator_;
	std::unique_ptr<PrimerDeterminator> pDeterminator_;

	void initAllAddLenCutsRefs(const InitPars & pars);

	void initMidDeterminator(const MidDeterminator::MidDeterminePars & midSearchPars);
	void initPrimerDeterminator();

	[[nodiscard]] bool hasTarget(const std::string & target) const;

	[[nodiscard]] VecStr getTargets() const;

	[[nodiscard]] VecStr getMids() const;

	[[nodiscard]] bool hasMid(const std::string & mid) const;
	void addTarget(const std::string & primerName, const std::string & forPrimer,
			const std::string & revPrimer);

	void addMid(const std::string & midNmae, const std::string & barcode);
	void addMid(const std::string & midNmae, const std::string & forBarcode, const std::string & revBarcode);

	[[nodiscard]] bool hasMultipleTargets() const;

	[[nodiscard]] bool containsMids() const;
	[[nodiscard]] bool containsTargets() const;
	[[nodiscard]] bool screeningForPossibleContamination() const;

	void writeIdFile(const OutOptions & outOpts) const;
	void writeIdFile(const OutOptions & outOpts, const VecStr & targets) const;

	[[nodiscard]] table genLenCutOffs(const VecStr & targets) const;
	[[nodiscard]] table genOverlapStatuses(const VecStr & targets) const;

  /**
   * @brief The k-mers of the targets as a headerless table of target and k-mer, decoded from allKmersPerTarget_
   * @param kmerLength the length of the k-mers in allKmersPerTarget_
   */
  [[nodiscard]] table genKmerCounts(const VecStr & targets, uint32_t kmerLength) const;


	[[nodiscard]] std::vector<seqInfo> getRefSeqs(const VecStr & targets) const;
	void checkMidNamesThrow() const;

	static std::map<std::string, PrimersAndMids::Target::lenCutOffs> readInLenCutOffs(
			const bfs::path & lenCutOffsFnp);

	void addLenCutOffs(const bfs::path& lenCutOffsFnp);

	void addOverLapStatuses(const bfs::path& overlapStatuses);

	/**
	 * @brief Read in the kmers per target into allKmersPerTarget_ and set uniqueKmersToTargetPerTarget_ from them
	 * @param kmersPerTargetFnp table of 1)target,2)kmer, either all kmers per target or already unique kmers
	 * @param ignoreMissingTargets don't throw if the table and targets_ don't have the same targets
	 * @return the kmer length
	 */
	uint32_t addKmerCounts(const bfs::path& kmersPerTargetFnp, bool ignoreMissingTargets = false);

	/**
	 * @brief Set allKmersPerTarget_ and uniqueKmersToTargetPerTarget_ from the forward strand of each target's reference seqs
	 */
	void genKmerCountsFromRefSeqs(uint32_t kmerLen = 19);

	void addOverLapStatuses(const std::vector<PairedReadProcessor::ReadPairOverLapStatus>& allStatus);

	void addRefSeqs(const bfs::path& refDirectory);

	void setRefSeqsKInfos(uint32_t klen, bool setRevComp);

	void addDefaultLengthCutOffs(uint32_t minLength, uint32_t maxLength);


	[[nodiscard]] uint32_t getMaxMIDSize() const;

	/**
	 * @brief A primer as one sequence, e.g. for a PMO, primers given as comma separated alternatives are combined into a degenerate sequence
	 * @param rawPrimer the primer as given in the primers file, alternatives can have degenerate bases but have to be the same length
	 * @return the primer as given when it has no alternatives, otherwise the upper case degenerate sequence
	 */
	[[nodiscard]] static std::string combinePrimerAlternatives(const std::string & rawPrimer);

};

}  // namespace njhseq

