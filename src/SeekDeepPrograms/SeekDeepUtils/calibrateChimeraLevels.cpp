//
// Created on 12/3/26.
//
// Run-level calibration of the chimera score (njhseq ChimeraScore.hpp) and scoring of an allele table with it.
//

#include "SeekDeepUtilsRunner.hpp"

#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <njhseq/objects/collapseObjects/chimeraScore/ChimeraScore.hpp>
#include <njhseq/objects/collapseObjects/collapser.hpp>

namespace njhseq {

namespace {

/**@brief haplotypes per target per sample, identical sequences of a sample x target summed */
using HapsByTargetBySample = std::map<std::string, std::map<std::string, std::vector<chimeraScore::HapReads>>>;

struct HapInputPars {
	bfs::path tableFnp;
	std::string sampleColName = "sample";
	std::string targetColName = "target";
	std::string seqColName = "seq";
	std::string readsColName = "reads";
	bfs::path clusterFilesFnp;

	void setOptions(seqSetUp & setUp) {
		setUp.setOption(tableFnp, "--table",
				"Tab delimited haplotype table, one row per sample, target and haplotype with its reads (e.g. allSampleClustersInfo or a dada2/MAD4HatTeR allele table); give this or --clusterFiles",
				false, "Input");
		setUp.setOption(sampleColName, "--sampleColName", "sample column in --table", false, "Input");
		setUp.setOption(targetColName, "--targetColName", "target column in --table", false, "Input");
		setUp.setOption(seqColName, "--seqColName", "haplotype sequence column in --table", false, "Input");
		setUp.setOption(readsColName, "--readsColName", "read count column in --table", false, "Input");
		setUp.setOption(clusterFilesFnp, "--clusterFiles",
				"Tab delimited file with columns sample, target and file: the clusterDown output (fasta/fastq, read counts in the names, _t<count>) of each sample (replicate) x target; give this or --table",
				false, "Input");
		if (tableFnp.empty() == clusterFilesFnp.empty()) {
			setUp.failed_ = true;
			setUp.addWarning("Give exactly one of --table or --clusterFiles");
		}
	}

	HapsByTargetBySample read() const {
		std::map<std::string, std::map<std::string, std::unordered_map<std::string, double>>> summed;
		if (!tableFnp.empty()) {
			TableReader reader(TableIOOpts::genTabFileIn(tableFnp));
			reader.header_.checkForColumnsThrow(VecStr { sampleColName, targetColName, seqColName, readsColName }, __PRETTY_FUNCTION__);
			const auto samplePos = reader.header_.getColPos(sampleColName);
			const auto targetPos = reader.header_.getColPos(targetColName);
			const auto seqPos = reader.header_.getColPos(seqColName);
			const auto readsPos = reader.header_.getColPos(readsColName);
			VecStr row;
			while (reader.getNextRow(row)) {
				summed[row[targetPos]][row[samplePos]][row[seqPos]] += njh::StrToNumConverter::stoToNum<double>(row[readsPos]);
			}
		} else {
			TableReader reader(TableIOOpts::genTabFileIn(clusterFilesFnp));
			reader.header_.checkForColumnsThrow(VecStr { "sample", "target", "file" }, __PRETTY_FUNCTION__);
			VecStr row;
			while (reader.getNextRow(row)) {
				bfs::path fnp = row[reader.header_.getColPos("file")];
				SeqIOOptions opts(fnp, SeqIOOptions::getInFormatFromFnp(fnp), true);
				SeqInput seqReader(opts);
				seqReader.openIn();
				seqInfo seq;
				auto & bySeq = summed[row[reader.header_.getColPos("target")]][row[reader.header_.getColPos("sample")]];
				while (seqReader.readNextRead(seq)) {
					bySeq[seq.seq_] += seq.cnt_;
				}
			}
		}
		HapsByTargetBySample ret;
		for (const auto & target : summed) {
			for (const auto & sample : target.second) {
				auto & haps = ret[target.first][sample.first];
				for (const auto & seq : sample.second) {
					haps.emplace_back(seq.first, seq.second);
				}
				//deterministic order, most reads first
				std::stable_sort(haps.begin(), haps.end(), [](const chimeraScore::HapReads & a, const chimeraScore::HapReads & b) {
					return a.reads_ == b.reads_ ? a.seq_ < b.seq_ : a.reads_ > b.reads_;
				});
			}
		}
		return ret;
	}
};

}  // namespace

int SeekDeepUtilsRunner::calibrateChimeraLevels(const njh::progutils::CmdArgs & inputCommands) {
	HapInputPars inPars;
	ChimeraScoreCalibrator::Pars calPars;
	double fixedK = 0;
	bool dropDominantElsewhere = true;
	double minReads = 10;
	double minFrac = 0.005;
	bfs::path outFnp = "chimeraCalibration.tsv";
	bfs::path rowsOutFnp;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Calibrate the chimera score for a run: from every single crossover of each sample x target's top two haplotypes "
			"(seen or not), estimate the run's chimera level (mu0), one level per sample and the negative binomial dispersion (k) by grid search. "
			"The output goes to processClusters --chimeraCalibration (or SeekDeepUtils scoreChimeras)";
	inPars.setOptions(setUp);
	//same option name, meaning and default as processClusters --clusterCutOff, so the two steps agree unless set apart
	uint32_t clusterCutOff = 10;
	setUp.setOption(clusterCutOff, "--clusterCutOff",
			"The cluster size cut-off of the calls, as in processClusters --clusterCutOff (same default): a haplotype needs more than this many reads to be called, crossovers with fewer count as not seen. Use the same value in both",
			false, "Calibration");
	calPars.cut_ = clusterCutOff + 1;
	setUp.setOption(calPars.tau_, "--tau", "Prior sd of the sample levels (natural log)", false, "Calibration");
	setUp.setOption(fixedK, "--fixedK", "Use this negative binomial dispersion instead of estimating it (0 = estimate)", false, "Calibration");
	setUp.setOption(minReads, "--minReads", "Top two haplotypes need at least this many reads", false, "Calibration");
	setUp.setOption(minFrac, "--minFrac", "Top two haplotypes need at least this fraction of the sample x target", false, "Calibration");
	bool keepDominantElsewhere = false;
	setUp.setOption(keepDominantElsewhere, "--keepDominantElsewhere",
			"Keep calibration crossovers that are a dominant haplotype (rank 1-2, >= 10 reads, >= 10%) in another sample; by default they are left out as likely real recombinant strains, which keeps the dispersion estimate stable in large field runs and is what the default --chimeraLLRCutOff 1.5 was chosen with",
			false, "Calibration");
	dropDominantElsewhere = !keepDominantElsewhere;
	setUp.setOption(outFnp, "--calibrationOut", "Output calibration table", false, "Output");
	setUp.setOption(rowsOutFnp, "--calibrationRowsOut", "Also write the calibration rows to this file", false, "Output");
	setUp.setOption(setUp.pars_.ioOptions_.out_.overWriteFile_, "--overWrite", "Overwrite existing output files", false, "Output");
	setUp.finishSetUp(std::cout);
	if (fixedK > 0) {
		calPars.estimateK_ = false;
		calPars.fixedK_ = fixedK;
	}
	auto haps = inPars.read();
	std::vector<chimeraScore::CalibrationRow> rows;
	for (const auto & target : haps) {
		for (const auto & sample : target.second) {
			auto stRows = chimeraScore::calibrationRows(sample.first, target.first, sample.second, minReads, minFrac);
			rows.insert(rows.end(), stRows.begin(), stRows.end());
		}
	}
	uint32_t dropped = 0;
	if (dropDominantElsewhere) {
		auto dominant = chimeraScore::dominantHaplotypes(haps);
		std::vector<chimeraScore::CalibrationRow> kept;
		for (const auto & row : rows) {
			auto search = dominant.find(row.target_);
			if (dominant.end() != search && njh::in(row.seq_, search->second)) {
				++dropped;
			} else {
				kept.emplace_back(row);
			}
		}
		rows = kept;
	}
	uint32_t seen = 0;
	std::set<std::string> samples;
	for (const auto & row : rows) {
		if (row.reads_ >= calPars.cut_) {
			++seen;
		}
		samples.emplace(row.sample_);
	}
	if (setUp.pars_.verbose_) {
		std::cout << "calibration rows: " << rows.size() << " (" << seen << " seen) from " << samples.size() << " samples";
		if (dropDominantElsewhere) {
			std::cout << ", " << dropped << " dropped as dominant elsewhere";
		}
		std::cout << std::endl;
	}
	if (!rowsOutFnp.empty()) {
		OutOptions rowsOutOpts(rowsOutFnp);
		rowsOutOpts.overWriteFile_ = setUp.pars_.ioOptions_.out_.overWriteFile_;
		OutputStream rowsOut(rowsOutOpts);
		rowsOut << "sample\ttarget\tseq\ty\tN\tw\tfA\tfB\tbp_mid\tsnps\n";
		for (const auto & row : rows) {
			rowsOut << row.sample_ << "\t" << row.target_ << "\t" << row.seq_ << "\t" << row.reads_ << "\t" << row.totalReads_
					<< "\t" << row.w_ << "\t" << row.fA_ << "\t" << row.fB_ << "\t" << row.bpMid_ << "\t" << row.snps_ << "\n";
		}
	}
	ChimeraScoreCalibrator calibrator(calPars);
	auto cal = calibrator.calibrate(rows);
	cal.writeTable(outFnp, setUp.pars_.ioOptions_.out_.overWriteFile_);
	if (setUp.pars_.verbose_) {
		std::vector<double> levels;
		for (const auto & lev : cal.sampleLevels_) {
			levels.emplace_back(lev.second);
		}
		std::cout << "mu0: " << cal.mu0_ << ", k: " << cal.k_ << ", pi: " << cal.pi_
				<< ", sample level sd: " << vectorStandardDeviationSamp(levels) << std::endl;
	}
	return 0;
}

int SeekDeepUtilsRunner::scoreChimeras(const njh::progutils::CmdArgs & inputCommands) {
	HapInputPars inPars;
	bfs::path calibrationFnp;
	ChimeraOpts chiOpts;
	chiOpts.scoreOpts_.use_ = true;
	bfs::path outFnp = "chimeraScores.tsv";
	uint32_t numThreads = 1;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Score every haplotype of a haplotype table that is a single crossover of two other haplotypes of its sample x target "
			"(>= --minParentReads, >= --minParentFrac) with the chimera score: S = log10(reads / expected chimera reads), "
			"LLR = log10(real / chimera); marked when LLR < --llrCutOff";
	inPars.setOptions(setUp);
	setUp.setOption(calibrationFnp, "--chimeraCalibration", "Calibration table from calibrateChimeraLevels", true, "Chimeras");
	setUp.setOption(chiOpts.scoreOpts_.llrCutOff_, "--chimeraLLRCutOff", "Mark as chimeric when LLR is below this", false, "Chimeras");
	setUp.setOption(chiOpts.scoreOpts_.minParentReads_, "--minParentReads", "Parents need at least this many reads", false, "Chimeras");
	setUp.setOption(chiOpts.scoreOpts_.minParentFrac_, "--minParentFrac", "Parents need at least this fraction of the sample x target", false, "Chimeras");
	setUp.setOption(chiOpts.scoreOpts_.minWindow_, "--minWindow", "A parent pair counts only when its switch window (possible breakpoints) is at least this; candidates with no such pair are not scored (1 = off)", false, "Chimeras");
	setUp.setOption(numThreads, "--numThreads", "Number of threads");
	setUp.setOption(outFnp, "--scoresOut", "Output score table", false, "Output");
	setUp.setOption(setUp.pars_.ioOptions_.out_.overWriteFile_, "--overWrite", "Overwrite existing output files", false, "Output");
	setUp.finishSetUp(std::cout);
	chiOpts.scoreOpts_.calibration_ = std::make_shared<ChimeraScoreCalibration>(ChimeraScoreCalibration::readTable(calibrationFnp));
	auto haps = inPars.read();
	std::vector<std::pair<std::string, std::string>> targetSamples;
	uint64_t maxLen = 0;
	for (const auto & target : haps) {
		for (const auto & sample : target.second) {
			targetSamples.emplace_back(target.first, sample.first);
			for (const auto & hap : sample.second) {
				maxLen = std::max<uint64_t>(maxLen, hap.seq_.size());
			}
		}
	}
	CollapserOpts colOpts;
	collapser collapserObj(colOpts);
	njh::concurrent::LockableQueue<std::pair<std::string, std::string>> queue(targetSamples);
	std::mutex outMut;
	table out;
	std::function<void()> scoreSamples = [&]() {
		std::pair<std::string, std::string> ts;
		while (queue.getVal(ts)) {
			std::vector<seqInfo> reads;
			for (const auto & hap : haps.at(ts.first).at(ts.second)) {
				seqInfo seq(njh::pasteAsStr(ts.first, ".", reads.size()), hap.seq_);
				seq.cnt_ = hap.reads_;
				reads.emplace_back(seq);
			}
			auto scores = collapserObj.scoreChimeras(reads, chiOpts, ts.second);
			if (scores.content_.empty()) {
				continue;
			}
			//add the target and the sequences (read names are target.index, CHI_ when marked)
			VecStr seqs;
			for (const auto & row : scores.content_) {
				auto name = row[scores.getColPos("read")];
				if (njh::beginsWith(name, "CHI_")) {
					name = name.substr(4);
				}
				auto idx = njh::StrToNumConverter::stoToNum<uint32_t>(name.substr(name.rfind('.') + 1));
				seqs.emplace_back(reads[idx].seq_);
			}
			scores.addColumn(VecStr { ts.first }, "target");
			scores.addColumn(seqs, "seq");
			std::lock_guard<std::mutex> lock(outMut);
			if (out.columnNames_.empty()) {
				out = scores;
			} else {
				out.rbind(scores, false);
			}
		}
	};
	njh::concurrent::runVoidFunctionThreaded(scoreSamples, numThreads);
	if (out.columnNames_.empty()) {
		std::cout << "no crossover candidates found" << std::endl;
		return 0;
	}
	auto outOpts = TableIOOpts::genTabFileOut(outFnp, true);
	outOpts.out_.overWriteFile_ = setUp.pars_.ioOptions_.out_.overWriteFile_;
	out.outPutContents(outOpts);
	return 0;
}

}  // namespace njhseq
