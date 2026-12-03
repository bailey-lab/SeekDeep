#pragma once
//

//  SeekDeepUtilsRunner.hpp
//
//  Created by Nick Hathaway on 2015/06/24.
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
//
#include "SeekDeepUtilsSetUp.hpp"
#include "SeekDeep/server.h"
#include "SeekDeep/objects.h"

namespace njhseq {

class SeekDeepUtilsRunner : public njh::progutils::ProgramRunner {
 public:
  SeekDeepUtilsRunner();
  
  static int dryRunQualityFiltering(const njh::progutils::CmdArgs & inputCommands);
  static int runMultipleCommands(const njh::progutils::CmdArgs & inputCommands);

  static int setupTarAmpAnalysis(const njh::progutils::CmdArgs & inputCommands);
  static int replaceUnderscores(const njh::progutils::CmdArgs & inputCommands);

  static int genTargetInfoFromGenomes(const njh::progutils::CmdArgs & inputCommands);
  static int assignTargetGenomes(const njh::progutils::CmdArgs & inputCommands);
  static int ampliconReadQC(const njh::progutils::CmdArgs & inputCommands);
  static int testForFoldbacks(const njh::progutils::CmdArgs & inputCommands);
  static int nanoporeAmpliconReadQC(const njh::progutils::CmdArgs & inputCommands);

  static int benchmarkControlMixturesOnProcessedClustersDir(const njh::progutils::CmdArgs & inputCommands);
  static int benchmarkTarAmpControlMixtures(const njh::progutils::CmdArgs & inputCommands);
  static int benchmarkMultiTarAmpControlMixtures(const njh::progutils::CmdArgs & inputCommands);
  static int mixturesToExpectedPmo(const njh::progutils::CmdArgs & inputCommands);

  static int gatherInfoOnTargetedAmpliconSeqFile(const njh::progutils::CmdArgs & inputCommands);

  static int getPossibleSampleNamesFromRawInput(const njh::progutils::CmdArgs & inputCommands);
  static int SampleBarcodeFileToSeekDeepInput(const njh::progutils::CmdArgs & inputCommands);

  static int primersToFasta(const njh::progutils::CmdArgs & inputCommands);
  static int deRepPopClusDir(const njh::progutils::CmdArgs & inputCommands);

  static int alleleTableToSeekDeepProcessClusters(const njh::progutils::CmdArgs & inputCommands);

  static int calibrateChimeraLevels(const njh::progutils::CmdArgs & inputCommands);
  static int scoreChimeras(const njh::progutils::CmdArgs & inputCommands);


  static int combineBasicResultsFiles(const njh::progutils::CmdArgs & inputCommands);

  static int variantCallOnSeqAndProtein(const njh::progutils::CmdArgs & inputCommands);
  // static int variantCallOnSeqAndProteinPost(const njh::progutils::CmdArgs & inputCommands);



};

} // namespace njhseq
