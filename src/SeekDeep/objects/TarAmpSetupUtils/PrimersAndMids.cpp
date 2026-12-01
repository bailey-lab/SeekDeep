/*
 * PrimersAndMids.cpp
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
#include "PrimersAndMids.hpp"

#include <njhseq/objects/kmer/TwoBitKmerEncoder.hpp>
#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <njhseq/objects/kmer/KmerGatherer.hpp>
#include <njhseq/objects/kmer/KmerCollectionIO.hpp>


namespace njhseq {
PrimersAndMids::Target::lenCutOffs::lenCutOffs(uint32_t minLen, uint32_t maxLen,
		const bool mark) :
		minLenChecker_(ReadCheckerLenAbove(minLen, mark)), maxLenChecker_(
				ReadCheckerLenBelow(maxLen, mark)) {
}


PrimersAndMids::Target::Target(const std::string & name,
		const std::string & forPrimer, const std::string & revPrimer) :
		info_(name, forPrimer, revPrimer),
		overlapStatuses_({PairedReadProcessor::ReadPairOverLapStatus::NOOVERLAP}) {
}

void PrimersAndMids::Target::addLenCutOff(uint32_t minLen, uint32_t maxLen,
		bool mark) {
	lenCuts_ = std::make_shared<lenCutOffs>(minLen, maxLen, mark);
}

void PrimersAndMids::Target::setRefKInfos(uint32_t klen, bool setRevComp) {
	refKInfos_.clear();
	for (const auto & ref : refs_) {
		refKInfos_.emplace_back(ref.seq_, klen, setRevComp);
	}
}

void PrimersAndMids::Target::addSingleRef(const seqInfo & ref) {
	if (info_.primerPairName_ == ref.name_) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__
				<< ": error, adding ref that doesn't the target name" << "\n";
		ss << "TargetName: " << info_.primerPairName_ << "\n";
		ss << "AddingRefName: " << ref.name_ << "\n";
	}
	refs_.emplace_back(ref);
}
void PrimersAndMids::Target::addMultileRef(const std::vector<seqInfo> & refs) {
	//mutliple refs so no name matchig
	addOtherVec(refs_, refs);
}


PrimersAndMids::PrimersAndMids(
		const std::map<std::string, Target> & targets) :
		targets_(targets) {

}





PrimersAndMids::PrimersAndMids(const bfs::path & idFileFnp) : idFile_(idFileFnp) {
	if (!bfs::exists(idFile_)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ": error, "
				<< njh::bashCT::boldRed(idFile_.string()) << " doesn't exist\n";
		throw std::runtime_error { ss.str() };
	}
	auto firstLine = njh::files::getFirstLine(idFileFnp);
	njh::strToLower(firstLine);
	if (!njh::beginsWith(firstLine, "gene")
			&& !njh::beginsWith(firstLine, "target")
				&& !njh::beginsWith(firstLine, "id")) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ": error the id file "
				<< njh::bashCT::boldRed(idFile_.string())
				<< " should start with either target, target_name, gene, or id (case insensitive)\n";
		ss << "line: " << firstLine << "\n";
		throw std::runtime_error { ss.str() };
				}
	bool readingPrimers = false;
	bool readingMids = false;
	InputStream idFile{InOptions{idFileFnp}};
	std::string line;
	while (njh::files::crossPlatGetline(idFile, line)) {
		if (njh::beginsWith(line, "#") || njh::allWhiteSpaceStr(line)) {
			continue;
		}
		auto lowerLine = njh::strToLowerRet(line);
		auto lowerLineToks = njh::tokenizeString(lowerLine, "whitespace");

		if (lowerLineToks.size() > 1 &&
				("gene" == lowerLineToks[0]
				|| "target" == lowerLineToks[0]
				|| "target_name" == lowerLineToks[0])) {
			readingPrimers = true;
			readingMids = false;
				} else if (lowerLineToks.size() > 1 && "id" == lowerLineToks[0]) {
					readingPrimers = false;
					readingMids = true;
				} else if (readingPrimers) {
					auto toks = njh::tokenizeString(line, "whitespace");
					if (3 != toks.size()) {
						std::stringstream ss;
						ss << __PRETTY_FUNCTION__ << ": error in id file "
								<< njh::bashCT::boldRed(idFile_.string())
								<< " primer line should contain 3 items not " << toks.size() << "\n";
						ss << "line: " << line << "\n";
						throw std::runtime_error { ss.str() };
					}
					addTarget(toks[0], toks[1], toks[2]);
				} else if (readingMids) {
					auto toks = njh::tokenizeString(line, "whitespace");
					if (2 != toks.size() && 3 != toks.size() ) {
						std::stringstream ss;
						ss << __PRETTY_FUNCTION__ << ": error in id file "
								<< njh::bashCT::boldRed(idFile_.string())
								<< " barcode line should contain 2 or 3 items not " << toks.size()
								<< "\n";
						ss << "line: " << line << "\n";
						throw std::runtime_error { ss.str() };
					}
					if (2 == toks.size()) {
						addMid(toks[0], toks[1]);
					} else if (3 == toks.size()) {
						//addMid(toks[0], toks[1]);
						addMid(toks[0], toks[1], toks[2]);
					}
				}
	}
}

bool PrimersAndMids::hasTarget(const std::string & target) const {
	return targets_.end() != targets_.find(target);
}

VecStr PrimersAndMids::getTargets() const {
	auto ret = njh::getVecOfMapKeys(targets_);
	njh::sort(ret);
	return ret;
}

VecStr PrimersAndMids::getMids() const {
	auto ret = njh::getVecOfMapKeys(mids_);
	njh::sort(ret);
	return ret;
}

bool PrimersAndMids::hasMid(const std::string & mid) const {
	return mids_.end() != mids_.find(mid);
}

void PrimersAndMids::addTarget(const std::string & primerName,
		const std::string & forPrimer, const std::string & revPrimer) {
	if (hasTarget(primerName)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ": error, already have "
				<< njh::bashCT::boldRed(primerName) << "\n";
		throw std::runtime_error { ss.str() };
	}
	targets_.emplace(primerName, Target(primerName, forPrimer, revPrimer));
}

void PrimersAndMids::addMid(const std::string & midNmae,
		const std::string & barcode) {
	if (hasMid(midNmae)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ": error, already have "
				<< njh::bashCT::boldRed(midNmae) << "\n";
		throw std::runtime_error { ss.str() };
	}
	mids_.emplace(midNmae, MidDeterminator::MID(midNmae, barcode));
}

void PrimersAndMids::addMid(const std::string & midNmae,
		const std::string & forBarcode, const std::string & revBarcode) {
	if (hasMid(midNmae)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ": error, already have "
				<< njh::bashCT::boldRed(midNmae) << "\n";
		throw std::runtime_error { ss.str() };
	}
	mids_.emplace(midNmae, MidDeterminator::MID(midNmae, forBarcode, revBarcode));
}




bool PrimersAndMids::hasMultipleTargets() const {
	return targets_.size() > 1;
}

bool PrimersAndMids::containsMids() const {
	return !mids_.empty();
}

bool PrimersAndMids::containsTargets() const {
	return !targets_.empty();
}

bool PrimersAndMids::screeningForPossibleContamination() const {
	bool hasRefs = false;
	for(const auto & tar : targets_){
		if(!tar.second.refs_.empty()){
			hasRefs = true;
			break;
		}
	}
	return hasRefs;
}





void PrimersAndMids::writeIdFile(const OutOptions & outOpts) const {
	std::ofstream idFileOut;
	openTextFile(idFileOut, outOpts);
	idFileOut << "target\tforward\treverse\n";
	auto pKeys = getTargets();
	njh::sort(pKeys);
	for (const auto & pKey : pKeys) {
		idFileOut << pKey << "\t" << targets_.at(pKey).info_.forwardPrimerRaw_ << "\t"
				<< targets_.at(pKey).info_.reversePrimerRaw_ << "\n";
	}
	if (containsMids()) {
		idFileOut << "id\tbarcode\n";
		auto mKeys = getMids();
		njh::sort(mKeys);
		for (const auto & mKey : mKeys) {
			idFileOut << mKey
					<< "\t" << (nullptr != mids_.at(mKey).forwardBar_ ? mids_.at(mKey).forwardBar_->bar_->motifOriginal_: "")
					<<         (nullptr != mids_.at(mKey).reverseBar_ ? "\t" + mids_.at(mKey).reverseBar_->bar_->motifOriginal_: "")<< "\n";
		}
	}
}

void PrimersAndMids::writeIdFile(const OutOptions & outOpts,
		const VecStr & targets) const {
	std::ofstream idFileOut;
	openTextFile(idFileOut, outOpts);
	idFileOut << "target\tforward\treverse\n";
	auto pKeys = getTargets();
	njh::sort(pKeys);
	for (const auto & pKey : pKeys) {
		if (njh::in(pKey, targets)) {
			idFileOut << pKey << "\t" << targets_.at(pKey).info_.forwardPrimerRaw_
					<< "\t" << targets_.at(pKey).info_.reversePrimerRaw_ << "\n";
		}
	}
	if (containsMids()) {
		idFileOut << "id\tbarcode\n";
		auto mKeys = getMids();
		njh::sort(mKeys);
		for (const auto & mKey : mKeys) {
			idFileOut << mKey
					<< "\t" << (nullptr != mids_.at(mKey).forwardBar_ ? mids_.at(mKey).forwardBar_->bar_->motifOriginal_: "")
					<<         (nullptr != mids_.at(mKey).reverseBar_ ? "\t" + mids_.at(mKey).reverseBar_->bar_->motifOriginal_: "")<< "\n";
		}
	}
}

table PrimersAndMids::genLenCutOffs(const VecStr & targets) const {
	table ret(VecStr { "target", "minlen", "maxlen" });
	for (const auto & tar : targets) {
		if (!hasTarget(tar)) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ": error, doesn't contain " << tar
					<< std::endl;
			throw std::runtime_error { ss.str() };
		}
		if (nullptr != targets_.at(tar).lenCuts_) {
			ret.addRow(tar, targets_.at(tar).lenCuts_->minLenChecker_.minLen_,
					targets_.at(tar).lenCuts_->maxLenChecker_.maxLen_);
		}
	}
	return ret;
}

table PrimersAndMids::genKmerCounts(const VecStr & targets, uint32_t kmerLength) const {
	table outTab(VecStr{"set", "kmer"});
	outTab.hasHeader_ = false;
	const TwoBitKmerEncoder hasher(kmerLength);
	for(const auto & tar : targets){
		if (!hasTarget(tar)) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ": error, doesn't contain " << tar
				 << std::endl;
			throw std::runtime_error { ss.str() };
		}
		for(const auto hashedKmer : allKmersPerTarget_.at(tar)){
			outTab.addRow(tar, hasher.decode(hashedKmer));
		}
	}
	return outTab;
}

table PrimersAndMids::genOverlapStatuses(const VecStr & targets) const {
	table ret(VecStr { "target", "status"});
	for (const auto & tar : targets) {
		if (!hasTarget(tar)) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ": error, doesn't contain " << tar
					<< std::endl;
			throw std::runtime_error { ss.str() };
		}
		if(!targets_.at(tar).overlapStatuses_.empty()){
			VecStr statusesStr;
			for(const auto & status : targets_.at(tar).overlapStatuses_){
				statusesStr.emplace_back(PairedReadProcessor::getOverlapStatusStr(status));
			}
			njh::sort(statusesStr);
			ret.addRow(tar, njh::conToStr(statusesStr, ","));
		}
	}
	return ret;
}


std::vector<seqInfo> PrimersAndMids::getRefSeqs(const VecStr & targets) const {
	std::vector<seqInfo> ret;
	for (const auto & tar : targets) {
		if (!hasTarget(tar)) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ": error, doesn't contain " << tar
					<< std::endl;
			throw std::runtime_error { ss.str() };
		}
		if (!targets_.at(tar).refs_.empty()) {
			addOtherVec(ret, targets_.at(tar).refs_);
		}
	}
	return ret;
}

void PrimersAndMids::checkMidNamesThrow() const {
	std::stringstream ss;
	ss << __PRETTY_FUNCTION__ << ": error\n";
	bool failed = false;
	std::regex pat{"(^MID)([0-9]+$)"};
	std::smatch match;
	for (const auto & mid : mids_) {
		if(!std::regex_match(mid.second.name_, match, pat)){
			ss << "MID names need to begin with MID and end with a number: failed " << njh::bashCT::red
				<< mid.second.name_ << njh::bashCT::reset << "\n";
			failed = true;
		}
	}
	if (failed) {
		throw std::runtime_error { ss.str() };
	}
}


std::map<std::string, PrimersAndMids::Target::lenCutOffs> PrimersAndMids::readInLenCutOffs(const bfs::path & lenCutOffsFnp){
	std::map<std::string, PrimersAndMids::Target::lenCutOffs> ret;
	table lenCutTab = table(lenCutOffsFnp.string(), "whitespace", true);
	njh::for_each(lenCutTab.columnNames_,
			[](std::string & str) {stringToLower(str);});
	lenCutTab.setColNamePositions();
	lenCutTab.checkForColumnsThrow(VecStr{"target", "minlen", "maxlen"}, __PRETTY_FUNCTION__);
	for (const auto & row : lenCutTab.content_) {
		ret.emplace(row[lenCutTab.getColPos("target")],
				PrimersAndMids::Target::lenCutOffs { estd::stou(
						row[lenCutTab.getColPos("minlen")]), estd::stou(
						row[lenCutTab.getColPos("maxlen")]) });
	}
	return ret;
}

void PrimersAndMids::checkIfMIdsOrPrimersReadInThrow(
		const std::string & funcName) const {
	if (getMids().empty() && getTargets().empty()) {
		std::stringstream ss;
		ss << funcName << ", failed to read either targets or primers from "
				<< idFile_ << "\n";
		throw std::runtime_error { ss.str() };
	}
}

void PrimersAndMids::initAllAddLenCutsRefs(const InitPars & pars){
	//init mids
	if(containsMids()){
		initMidDeterminator(pars.mPars_);
	}

	//init primers
	if(containsTargets()){
		initPrimerDeterminator();
	}

	//add in any length cuts if any
	if(!pars.lenCutOffFilename_.empty()){
		addLenCutOffs(pars.lenCutOffFilename_);
	}

	//add in ref sequences if any
	if(!pars.comparisonSeqFnp_.empty()){
		addRefSeqs(pars.comparisonSeqFnp_);
		setRefSeqsKInfos(pars.compKmerLen_, true);
	}
}

void PrimersAndMids::initMidDeterminator(const MidDeterminator::MidDeterminePars & midSearchPars){
	if(mids_.empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error mids_ are empty, can't init mid determinator" << "\n";
		throw std::runtime_error{ss.str()};
	}
	mDeterminator_ = std::make_unique<MidDeterminator>(idFile_,midSearchPars);
}

void PrimersAndMids::initPrimerDeterminator(){
	if(targets_.empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error targets_ are empty, can't init primer determinator" << "\n";
		throw std::runtime_error{ss.str()};
	}
	std::unordered_map<std::string, PrimerDeterminator::primerInfo> pInfos;
	for(const auto & tar : targets_){
		pInfos.emplace(tar.second.info_.primerPairName_, tar.second.info_);
	}
	pDeterminator_ = std::make_unique<PrimerDeterminator>(pInfos);
}

void PrimersAndMids::genKmerCountsFromRefSeqs(uint32_t kmerLen) {

	VecStr missingRefSeqs;
	std::unordered_map<std::string, std::vector<seqInfo>> refSeqs;
	for(const auto & tar : targets_) {
		if(tar.second.refs_.empty()) {
			missingRefSeqs.emplace_back(tar.first);
		}else {
			refSeqs[tar.first] = tar.second.refs_;
		}
	}
	if(!missingRefSeqs.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "adding unique kmer sets for targets via ref seqs but the following targets don't have references uploaded: " << njh::conToStr(missingRefSeqs, ",")<< "\n";
		throw std::runtime_error{ss.str()};
	}
	KmerGatherer::KmerGathererPars kgatpars;
	kgatpars.kmerLength_ = kmerLen;
	kgatpars.allUpper_ = true;
	kgatpars.noRevComp_ = true;
	KmerGatherer kgat(kgatpars);
	allKmersPerTarget_ = kgat.getHashedKmerCollectionsFromSeqs(refSeqs);
	uniqueKmersToTargetPerTarget_ = KmerGatherer::filterToKmersUniqueToEachCollection(allKmersPerTarget_);
}



uint32_t PrimersAndMids::addKmerCounts(const bfs::path & kmersPerTargetFnp, bool ignoreMissingTargets){
  uint32_t klen = 0;
  allKmersPerTarget_ = KmerCollectionIO::readHashedCollections(kmersPerTargetFnp, klen);
  uniqueKmersToTargetPerTarget_ = KmerGatherer::filterToKmersUniqueToEachCollection(allKmersPerTarget_);
  VecStr missingTargets;
  for(const auto & name : getVectorOfMapKeys(targets_)){
    if(!njh::in(name, allKmersPerTarget_)){
      missingTargets.emplace_back(name);
    }
  }

  if(!ignoreMissingTargets && !missingTargets.empty()){
    std::stringstream ss;
    ss << __PRETTY_FUNCTION__ << ", error " << "missing the following targets from the kmer sets: " << njh::conToStr(missingTargets) << "\n";
    throw std::runtime_error { ss.str() };
  }

	VecStr addKmerTargetsButMissingFromTars;
	for(const auto & name : getVectorOfMapKeys(allKmersPerTarget_)){
		if(!njh::in(name, targets_)){
			addKmerTargetsButMissingFromTars.emplace_back(name);
		}
	}

	if(!ignoreMissingTargets && !addKmerTargetsButMissingFromTars.empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "kmer sets added for the following targets but no info for them in targets_ : " << njh::conToStr(addKmerTargetsButMissingFromTars) << "\n";
		throw std::runtime_error { ss.str() };
	}

  return klen;
}


void PrimersAndMids::addLenCutOffs(const bfs::path & lenCutOffsFnp){
	bool failedOverlapStatusProcessing = false;
	std::stringstream errorStream;

	std::map<std::string, PrimersAndMids::Target::lenCutOffs> ret;
	table lenCutTab(lenCutOffsFnp, "whitespace", true);
	njh::for_each(lenCutTab.columnNames_,
			[](std::string & str) {stringToLower(str);});
	lenCutTab.setColNamePositions();
	lenCutTab.checkForColumnsThrow(VecStr{"target", "minlen", "maxlen"}, __PRETTY_FUNCTION__);
	for (const auto & row : lenCutTab.content_) {
		if (!njh::in(row[lenCutTab.getColPos("target")], targets_)) {
			failedOverlapStatusProcessing = true;
			errorStream << __PRETTY_FUNCTION__ << ", error found "
					<< row[lenCutTab.getColPos("target")]
					<< " but it isn't a listed target in " << idFile_ << "\n";
			errorStream << "options are: "
					<< njh::conToStr(getVectorOfMapKeys(targets_), ", ") << "\n";
		}
		if (njh::in(row[lenCutTab.getColPos("target")], ret)) {
			failedOverlapStatusProcessing = true;
			errorStream << __PRETTY_FUNCTION__ << ", error already have "
					<< row[lenCutTab.getColPos("target")] << " in table" << "\n";
		}
		ret.emplace(row[lenCutTab.getColPos("target")],
				PrimersAndMids::Target::lenCutOffs { estd::stou(
						row[lenCutTab.getColPos("minlen")]), estd::stou(
						row[lenCutTab.getColPos("maxlen")]) });
	}

	for (const auto & tar : getTargets()) {
		if (!njh::in(tar, ret)) {
			std::cerr << __PRETTY_FUNCTION__
					<< ", warning, didn't indicate len cuts for " << tar
					<< " cut offs will be automatically determined based on median read length for reads found for target"
					<< "\n";
		}
	}

	if (failedOverlapStatusProcessing) {
		throw std::runtime_error { errorStream.str() };
	}
	for(const auto & tlenCut : ret){
		targets_.at(tlenCut.first).addLenCutOff(
				tlenCut.second.minLenChecker_.minLen_,
				tlenCut.second.maxLenChecker_.maxLen_);
	}
}


void PrimersAndMids::addOverLapStatuses(const std::vector<PairedReadProcessor::ReadPairOverLapStatus> & allStatus){
	for(auto & tar : targets_){
		tar.second.overlapStatuses_ = allStatus;
	}
}

void PrimersAndMids::addOverLapStatuses(const bfs::path & overlapStatuses){
	table overlapStatusTab(overlapStatuses, "whitespace", true);
	std::unordered_map<std::string, std::vector<PairedReadProcessor::ReadPairOverLapStatus>> targetStatus;

	njh::for_each(overlapStatusTab.columnNames_,
			[](std::string & str) {stringToLower(str);});
	overlapStatusTab.setColNamePositions();
	overlapStatusTab.checkForColumnsThrow(VecStr{"target", "status"}, __PRETTY_FUNCTION__);
	bool failedOverlapStatusProcessing = false;
	std::stringstream errorStream;
	for (const auto & row : overlapStatusTab.content_) {
		if (!njh::in(row[overlapStatusTab.getColPos("target")], targets_)) {
			failedOverlapStatusProcessing = true;
			errorStream << __PRETTY_FUNCTION__ << ", error found "
					<< row[overlapStatusTab.getColPos("target")]
					<< " but it isn't a listed target in " << idFile_ << "\n";
			errorStream << "options are: "
					<< njh::conToStr(getVectorOfMapKeys(targets_), ", ") << "\n";
		}else if (njh::in(row[overlapStatusTab.getColPos("target")], targetStatus)) {
			failedOverlapStatusProcessing = true;
			errorStream << __PRETTY_FUNCTION__ << ", error already have "
					<< row[overlapStatusTab.getColPos("target")] << " in table" << "\n";
		} else {
			auto statusStr = njh::strToUpperRet(row[overlapStatusTab.getColPos("status")]);
			auto statuesToks = tokenizeString(statusStr, ",");
			std::vector<PairedReadProcessor::ReadPairOverLapStatus> statusesForTar;
			for (const auto & status : statuesToks) {
				if ("NOOVERLAP" == status) {
					statusesForTar.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::NOOVERLAP);
				} else if ("AUTO" == status) {
					statusesForTar.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::AUTO);
				} else if ("R1BEGINSINR2" == status) {
					statusesForTar.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::R1BEGINSINR2);
				} else if ("R1ENDSINR2" == status) {
					statusesForTar.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::R1ENDSINR2);
				} else if ("PERFECTOVERLAP" == status) {
					statusesForTar.emplace_back(PairedReadProcessor::ReadPairOverLapStatus::PERFECTOVERLAP);
				} else {
					failedOverlapStatusProcessing = true;
					errorStream << __PRETTY_FUNCTION__
							<< ", error status should be NOOVERLAP, R1BEGINSINR2, PERFECTOVERLAP, R1ENDSINR2, AUTO, not "
							<< status << "\n";
				}
			}

			if(njh::in(PairedReadProcessor::ReadPairOverLapStatus::NOOVERLAP, statusesForTar) && statusesForTar.size() > 1){
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error " << "can't combine NOOVERLAP with other overlap statuses" << "\n";
				throw std::runtime_error{ss.str()};
			}
			targetStatus[row[overlapStatusTab.getColPos("target")]] = statusesForTar;
		}
	}
	for(const auto & tar : getTargets()){
		if(!njh::in(tar, targetStatus)){
			failedOverlapStatusProcessing = true;
			errorStream << __PRETTY_FUNCTION__  << ", error, didn't indicate overlap status for " << tar << "\n";
		}
	}

	if (failedOverlapStatusProcessing) {
		throw std::runtime_error { errorStream.str() };
	}

	for(const auto & ts : targetStatus){
		targets_.at(ts.first).overlapStatuses_ = ts.second;
	}
}

void PrimersAndMids::setRefSeqsKInfos(uint32_t klen, bool setRevComp){
	for(auto & tar : targets_){
		tar.second.setRefKInfos(klen, setRevComp);
	}
}

void PrimersAndMids::addRefSeqs(const bfs::path & refSeqsDir){
	auto fastaFiles = njh::files::listAllFiles(refSeqsDir.string(), false, {
			std::regex { R"(.*\.fasta$)" } });
	VecStr found;
	auto tars = getTargets();
	bool foundOtherRefSeqs = false;
	std::stringstream errorStream;
	std::set<std::string> alreadyAdded;
	for (const auto & ff : fastaFiles) {
		auto tarName = bfs::basename(ff.first);
		found.emplace_back(tarName);
		if (!njh::in(tarName, targets_)) {
			foundOtherRefSeqs = true;
			errorStream << __PRETTY_FUNCTION__ << ", error found " << tarName << " but it isn't a listed target in " << idFile_ << "\n";
			errorStream << "options are: " << njh::conToStr(getVectorOfMapKeys(targets_), ", ") << "\n";
		} else if (njh::in(tarName, alreadyAdded)) {
			foundOtherRefSeqs = true;
			errorStream << __PRETTY_FUNCTION__ << ", error already have " << tarName << " in table" << "\n";
		} else {
			auto inOpts = SeqIOOptions::genFastaIn(ff.first.string(), false);
			SeqInput reader(inOpts);
			auto seqs = reader.readAllReads<seqInfo>();
			if (seqs.size() == 1) {
				targets_.at(tarName).addSingleRef(seqs.front());
			} else {
				targets_.at(tarName).addMultileRef(seqs);
			}
		}
	}
	for (const auto & tar : tars) {
		if (!njh::in(tar, found)) {
			std::cerr << __PRETTY_FUNCTION__
					<< ", warning, didn't find any ref sequences for " << tar
					<< " when loading sequences for others though" << "\n";
		}
	}
	if (foundOtherRefSeqs) {
		//for now leaving this out of reporting as projects with mixed targets will generate what is probably unnecessary warnings
		//std::cerr << errorStream.str() << std::endl;
	}
}


void PrimersAndMids::addDefaultLengthCutOffs(uint32_t minLength, uint32_t maxLength){
	for(auto & tar : targets_ ){
		if(nullptr == tar.second.lenCuts_){
			tar.second.addLenCutOff(minLength, maxLength);
		}
	}
}

uint32_t PrimersAndMids::getMaxMIDSize() const{
	uint32_t maxSize = 0;
	for(const auto & mid : mids_){
		if(nullptr != mid.second.forwardBar_ && mid.second.forwardBar_->bar_->size() > maxSize){
			maxSize = mid.second.forwardBar_->bar_->size();
		}
		if(nullptr != mid.second.reverseBar_ && mid.second.reverseBar_->bar_->size() > maxSize){
			maxSize = mid.second.reverseBar_->bar_->size();
		}
	}

	return maxSize;
}

std::string PrimersAndMids::combinePrimerAlternatives(const std::string & rawPrimer){
	if(std::string::npos == rawPrimer.find(',')){
		return rawPrimer;
	}
	VecStr alternatives;
	for(const auto & tok : njh::tokenizeString(njh::strToUpperRet(rawPrimer), ",")){
		if(!tok.empty()){
			alternatives.emplace_back(tok);
		}
	}
	if(alternatives.size() <= 1){
		return alternatives.empty() ? std::string{} : alternatives.front();
	}
	//the bases each code stands for as bits, A=1, C=2, G=4, T=8, and the code for each combination of bits
	const std::unordered_map<char, uint8_t> baseBits{
		{'A', 1}, {'C', 2}, {'G', 4}, {'T', 8}, {'U', 8},
		{'M', 3}, {'R', 5}, {'S', 6}, {'V', 7}, {'W', 9}, {'Y', 10}, {'H', 11}, {'K', 12}, {'D', 13}, {'B', 14}, {'N', 15}};
	const std::string codeForBits = "?ACMGRSVTWYHKDBN";
	const auto primerLen = alternatives.front().size();
	std::vector<uint8_t> bitsPerPosition(primerLen, 0);
	for(const auto & alt : alternatives){
		if(alt.size() != primerLen){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << "the alternatives in primer " << rawPrimer << " aren't all the same length, they can't be combined into one sequence" << "\n";
			throw std::runtime_error { ss.str() };
		}
		for(uint32_t pos = 0; pos < primerLen; ++pos){
			const auto bits = baseBits.find(alt[pos]);
			if(baseBits.end() == bits){
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error " << "unrecognized base " << alt[pos] << " in primer " << rawPrimer << "\n";
				throw std::runtime_error { ss.str() };
			}
			bitsPerPosition[pos] |= bits->second;
		}
	}
	std::string combined;
	combined.reserve(primerLen);
	for(const auto bits : bitsPerPosition){
		combined.push_back(codeForBits[bits]);
	}
	return combined;
}


}  // namespace njhseq
