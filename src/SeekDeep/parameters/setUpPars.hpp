#pragma once

/*
 * setUpPars.hpp
 *
 *  Created on: Nov 25, 2016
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
#include <njhseq/common.h>

#include <njhseq/programUtils/seqSetUp.hpp>
#include <njhseq/objects/seqObjects/Clusters/cluster.hpp>
#include <njhseq/objects/Gene/TranslatorByAlignment.hpp>
#include <njhseq/objects/collapseObjects/SampleCollapseCollection.hpp>




#include "SeekDeep/objects/IlluminaUtils/PairedReadProcessor.hpp"
#include "SeekDeep/objects/IlluminaUtils/PrimerDimerDetector.hpp"
#include "SeekDeep/objects/TarAmpSetupUtils/PrimersAndMids.hpp"
#include "SeekDeep/objects/IlluminaUtils/IlluminaNameFormatDecoder.hpp"
#include <njhseq/PopulationGeneticsUtils.h>
#include <njhseq/helpers/clusterCollapser.hpp>
#include "SeekDeep/utils/VariantCallInput.hpp"

namespace njhseq {

struct CoreExtractorPars{
	std::string idFileDelim = "whitespace";


  uint32_t smallFragmentCutoff = 50;
  uint32_t largeFragmentCutOff = 10000;
  bool rename = false;
  QualFilteringPars qPars_;
  uint32_t numberOfNs = 1;



  PrimerDeterminator::PrimerDeterminatorPars pDetPars;
  PrimerDeterminator::PrimerDeterminatorPars backEndpDetPars;

  bool noPrimers_{false};
  bool noReversePrimer_{false};

  PrimersAndMids::InitPars primIdsPars;

  std::string sampleName;

  bool keepUnfilteredReads = false;
  bool keepFilteredOff = false;
  void setCorePars(seqSetUp & setUp);

};

struct extractorPars{

	extractorPars();


	CoreExtractorPars corePars_;

  uint32_t minLen = std::numeric_limits<uint32_t>::max();
  uint32_t maxLength = std::numeric_limits<uint32_t>::max();


  bool illumina = false;


  uint32_t smallExtractReadCount = 5;
  bool filterOffSmallReadCounts = false;

	uint32_t trimAtQualCutOff = 2;
	bool trimAtQual = false;
	bool qualWindowTrim = false;

	bool trimToMaxLength = false;

};



struct ExtractorPairedEndPars{

	ExtractorPairedEndPars();
	CoreExtractorPars corePars_;



  PairedReadProcessor::ProcessParams pairProcessorParams_;
  std::vector<PairedReadProcessor::ReadPairOverLapStatus> defaultStatuses_;//{PairedReadProcessor::ReadPairOverLapStatus::NONE};
  uint32_t numThreads_ = 1;
  uint32_t primerCallCacheMaxEntries_ = 200000;
  bool noPrimerDimerReport_ = false;
  PrimerDimerDetector::DetectorPars primerDimerPars_;

};

struct clusterDownPars {
	bool development = false;

	cluster::snpBreakoutPars breakoutPars;
	bool breakoutClusters = false;

	std::string qualRep = "median";
	std::string sortBy = "totalCount";


	bool collapsingTandems = false;
	clusterCollapser::collapseTandemsPars collapseTandemPars;
	bool additionalOut = false;
	std::string additionalOutLocationFile;

	bfs::path initalParsFnp = "";
	std::string parameters;
	std::string binParameters;
	CollapseIterations intialParameters;
	CollapseIterations iteratorMap;
	CollapseIterations binIteratorMap;

	uint32_t minReadCountRequired = 3;
	// uint32_t clusterCutOff = 2;

  bool dontRecalLowFreqMismatchAndReRun = false;
  bool startWithSingles = false;
  bool leaveOutSinglets = false;
  // bool mapBackSinglets = false;
  // uint32_t singletCutOff = 1;

  bool createMinTree = false;
  std::string diffCutOffStr = "0.1";

  bool writeOutFinalInternalSnps = false;
  bool writeOutFinalAllByAllComparison = false;


  double compPerCutOff = .98;
  bool useCompPerCutOff = false;
  bool ionTorrent = false;
  bool illumina = false;
  bool illuminaAllowHomopolyers = false;
  bool illuminaAllLowMismatches = false;
  bool tech454 = false;
  uint32_t hq = 0;

  double otuPerc = .99;
  bool onHqPerId = false;
  bool onPerId = false;
	bool extra = false;
	uint32_t smallReadSize = 20;

	uint32_t trimFront = 0;
	uint32_t trimBack = 0;

	bool trimToLocal = false;
	uint32_t trimToWithin = 100;
	bool trimToOnlyMatching = false;
	seqInfo trimToSeq;
	bool trimmingToSeq = false;

	FullTrimReadsPars::trimSeqPars trimToSeqPars;


	bool useAllInput = false; // use all input reads even for large input
	uint32_t useCutOff = 50000; // the cut off for input size, will down sample the file if more than this, helps to control memory usage
	bool keepDownSampledFile = false; //keep the down sampled file;
	uint64_t downSampleSeed = 0; //seed for picking reads when down sampling
	bool downSampleSeedSet = false; //whether downSampleSeed was given, otherwise a random seed is used

	bool writeOutInitalSeqs = false;

	bool countIlluminaSampleNumbers_ = false;
	bool dontFilterToMostCommonIlluminaSampleNumber_ = false;
	std::string IlluminaSampleRegPatStr_ = IlluminaNameFormatDecoder::DefaultNameRegPatStr_;
	uint32_t IlluminaSampleNumberPos_ = IlluminaNameFormatDecoder::DefaultSampleNumberPos_;

//	std::string BackUpIlluminaSampleRegPatStr_ = "([A-Za-z0-9_]+):([0-9]+):([A-Za-z0-9-]+):([0-9]+):([0-9]+):([0-9]+):([0-9]+) ([12]):([NY]):([0-9]):([A-z0-9_-+]+):([A-z0-9_-+]+) ([A-z0-9_|+-]+)( .*)?";
//	uint32_t BackUpIlluminaSampleNumberPos_ = 13;
	std::string BackUpIlluminaSampleRegPatStr_ = "([A-Za-z0-9_]+):([0-9]+):([A-Za-z0-9-]+):([0-9]+):([0-9]+):([0-9]+):([0-9]+) ([12]):([NY]):([0-9]):([A-Za-z0-9_+:-]+) ([A-z0-9_|+-]+)( .*)?";
	uint32_t BackUpIlluminaSampleNumberPos_ = 12;

	SnapShotsOpts snapShotsOpts_;
};

struct processClustersPars {

	bool development = false;

	bool keepSampleInfoInMemory_ = false;
	bool popRepFromMembers = true; //! population haplotype sequence is one of its member sample haplotypes rather than the unweighted consensus
	bool writeSampleStatesImmediately_ = false; //! write each sample's files when it's dumped rather than keeping them in memory until the end
	bfs::path masterDir = ".";
  //bool noPopulation = false;
  std::string previousPopFilename;
  comparison previousPopErrors;

  uint32_t numThreads = 1;
  bool writeOutAllInfoFile = false;

  std::string parameters;
  std::string binParameters;

  bfs::path popSeqsFnp = "";

  VecStr excludeSamples;
	VecStr includeSamples;


//  TranslatorByAlignment::TranslatorByAlignmentPars transPars;
//  TranslatorByAlignment::RunPars variantCallerRunPars;
//  bfs::path knownAminoAcidChangesFnp;


  bool extra = false;
  double fracCutoff = 0.005;
  double withinReplicateFracCutOff = 0.001;

  uint32_t runsRequired = 0;
  //bool fracExcludeOnlyInFinalAverageFrac = false;

  bool collapseLowFreqOneOffs = false;
  double lowFreqMultiplier = 10;

  //exclude haplotypes whose k-mers are all in a haplotype at least kmerContainedLowFreqMultiplier times as frequent in the sample (PCR stutter)
  bool excludeLowFreqKmerContained = false;
  //also exclude haplotypes whose k-mers are split between such a haplotype and one other more frequent haplotype (PCR chimeras)
  bool excludeLowFreqKmerChimeras = false;
  double kmerContainedLowFreqMultiplier = 5;
  uint32_t kmerContainedKLength = 16;
  //exclude haplotypes that differ from a haplotype at least repeatVariantLowFreqMultiplier times as frequent in the sample only inside tandem repeats (PCR stutter in longer repeats, e.g. HRP2/CSP)
  bool excludeLowFreqRepeatVariants = false;
  double repeatVariantLowFreqMultiplier = 5;
  uint32_t repeatVariantMinUnitSize = 9;
  double repeatVariantMinCopyIdentity = 0.80;

  collapse::SampleCollapseCollection::performLowLevelFiltersPars lowLevelPopFiltPars_;

  bool keepChimeras = false;
  //leave out samples with fewer reads than this that had the sample's barcode read at both ends, 0 turns it off; only applies when the reads carry barcode end info
  //(nanopore one-end demultiplexing), run 3 PCR barcoding: 1 removed 15 of 16 wrong panel calls for 5 of 673 haplotypes
  uint32_t minBothEndsBarcodeReads = 1;
 // bool recheckChimeras = false;
  double chiCutOff = .40;
  PopNamesInfo experimentNames{"PopUID", VecStr{}, VecStr{} };
  std::string parametersPopulation;
  bool differentPar = false;
  bool popBoth = false;
  std::string sortBy = "fraction";
  CollapseIterations popIteratorMap;
  CollapseIterations iteratorMap;
  CollapseIterations binIteratorMap;
  bool eventBasedRef = false;
  bool writeExcludedOriginals = false;

  bool illumina = false;
  bool allowHomopolymerCollapse = false;
  bool ionTorrent = false;
  bool removeLowQualBases = false;
  uint32_t lowQualityCutOff = 3;
  std::string customCutOffs;
  std::string groupingsFile;
  bool noWriteGroupInfoFiles = false;
  bool writeGroupInfoFiles = false; //! write the per group tables under groups/, otherwise only groups/groupMetaData.json is written
  bool writeSampleDirs = false; //! write the per sample directories under samplesOutput/ and the final/ links to them
  bool writeSampleInputClusters = false; //! write sampleInputClusters, the per replicate sub clusters of every sample's clusters
  bool writePMO = false; //! write a minimum PMO, PMO.json.gz, needs pmoPrimersFnp
  bfs::path pmoPrimersFnp; //! id file with the primers for this target
  std::string pmoPanelName; //! panel name for the PMO, defaults to the experiment name
  std::string pmoPrimerTarget; //! target to look up in pmoPrimersFnp, defaults to the experiment name
  std::string pmoProgramVersion; //! SeekDeep version recorded in the PMO, defaults to the version of the runner processClusters runs under
  PmoGenomePars pmoGenomePars; //! the genome for the PMO when variants are called

  bool onPerId = false;
  bool plotRepAgreement = false;

  bool noTrees = false;

	bool noErrorsSet = false;
	bool strictErrorsSet = false;
	bool strictErrorsSetHq1 = false;
	uint32_t hqMismatches = 0;
	uint32_t stopAfter = 100;


	collapse::SampleCollapseCollection::conductResuceOperationsPars rescuePars_;

	bool rescueMatchingExpected = false;


	VecStr excludeControlSamples_; //controls that shouldn't be included in frequency and population level cut offs

	collapse::SampleCollapseCollection::PreFilteringCutOffs preFiltCutOffs;


  CollapseAndCallVariantsPars collapseVarCallPars;
  FinalHapsVariantCallPars finalHapsVarCallPars; //! calling variants on the final haplotypes like variantCallOnSeqAndProtein



};


struct makeSampleDirectoriesPars{
	bfs::path sampleNameFilename;
	bool separatedDirs = false;
};


}  // namespace njhseq




