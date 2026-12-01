//
// Created by Nicholas Hathaway on 7/23/24.
//

#include "SeekDeepUtilsRunner.hpp"
#include "SeekDeep/utils.h"


#include <njhseq/objects/kmer/KmerGatherer.hpp>
#include <njhseq/objects/kmer/KmerCollectionIO.hpp>
#include <njhseq/objects/kmer/TwoBitKmerEncoder.hpp>


namespace njhseq {

/**@brief Write what R1 and R2 would be for a target that gets analyzed as two separate targets, target-R1 and target-R2
 *
 * R1 reads in from the forward primer and R2 reads in from the reverse primer and is written in the direction it's sequenced so these
 * match the extracted mates. The same windows as the R1 and R2 regions in the beds (see genMateRegions in extractTargetsFromGenomes.cpp).
 * Sequences that become identical once shortened get collapsed with their names concatenated, the same as the target's fasta.
 *
 * @param primersRemovedSeqs the target's sequences with the primers removed
 * @param primer the target's primers, uses the shortest of each so the sequences cover as much as a read could
 * @param pairedEndLength the length of the reads
 * @param refSeqsDir the directory to write target-R1.fasta and target-R2.fasta to
 */
static void writeMateRefSeqs(const std::vector<seqInfo> & primersRemovedSeqs,
		const PrimerDeterminator::primerInfo & primer,
		uint32_t pairedEndLength,
		const bfs::path & refSeqsDir){
	auto basesPastPrimer = [&pairedEndLength](const std::vector<PrimerDeterminator::primerInfo::PrimerSeq> & primers){
		uint64_t shortest = std::numeric_limits<uint64_t>::max();
		for(const auto & primerSeq : primers){
			shortest = std::min<uint64_t>(shortest, len(primerSeq.info_));
		}
		return shortest < pairedEndLength ? pairedEndLength - shortest : 0;
	};
	const uint64_t r1Bases = basesPastPrimer(primer.fwds_);
	const uint64_t r2Bases = basesPastPrimer(primer.revs_);
	std::vector<seqInfo> r1Seqs;
	std::vector<seqInfo> r2Seqs;
	auto collapseInto = [](std::vector<seqInfo> & refs, const seqInfo & seq){
		for(auto & ref : refs){
			if(ref.seq_ == seq.seq_){
				ref.name_.append("-" + seq.name_);
				return;
			}
		}
		refs.emplace_back(seq);
	};
	for(const auto & seq : primersRemovedSeqs){
		if(r1Bases > 0){
			collapseInto(r1Seqs, seq.getSubRead(0, std::min<uint64_t>(r1Bases, len(seq))));
		}
		if(r2Bases > 0){
			const uint64_t size = std::min<uint64_t>(r2Bases, len(seq));
			auto r2Seq = seq.getSubRead(len(seq) - size, size);
			r2Seq.reverseComplementRead(false, true);
			collapseInto(r2Seqs, r2Seq);
		}
	}
	if(!r1Seqs.empty()){
		SeqOutput::write(r1Seqs, SeqIOOptions::genFastaOut(njh::files::make_path(refSeqsDir, primer.primerPairName_ + "-R1.fasta")));
	}
	if(!r2Seqs.empty()){
		SeqOutput::write(r2Seqs, SeqIOOptions::genFastaOut(njh::files::make_path(refSeqsDir, primer.primerPairName_ + "-R2.fasta")));
	}
}

int SeekDeepUtilsRunner::genTargetInfoFromGenomes(const njh::progutils::CmdArgs & inputCommands) {
	extractBetweenSeqsPars pars;

  KmerGatherer::KmerGathererPars countPars;
  countPars.noRevComp_ = true;
  countPars.kmerLength_ = 19;
  countPars.entropyFilter_ = 1.20;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Find each target's amplicon in a set of genomes by mapping its primers with bowtie2 and write the extracted sequences, plus forSeekDeep/ with refSeqs, lenCutOffs.txt, overlapStatuses.txt "
			"and the per target k-mer tables (allKmers.tab.txt.gz, uniqueKmers.tab.txt.gz) used by extractor, setupTarAmpAnalysis and extractorByKmerMatching";
	setUp.setOption(pars.primersFile, "--primers", "A file that contains three columns, target,forwardPrimer,reversePrimer 5` to 3` directions, same file as the input to SeekDeep", true);
	pars.verbose_ = setUp.pars_.verbose_;
	pars.debug_ = setUp.pars_.debug_;
	pars.setUpCoreOptions(setUp, true);
  countPars.numThreads_ = pars.pars.numThreads_;
	setUp.setOption(pars.minOverlap, "--minOverlap", "Minimum overlap for stitching");

  setUp.setOption(countPars.kmerLength_, "--uniqKmerLength", "k-mer length for the per target k-mer tables");
  setUp.setOption(countPars.allowableCharacters_, "--allowableCharactersForUniqKmer",
                  "Only count kmers with these allowable Characters");
  setUp.setOption(countPars.entropyFilter_, "--entropyFilterForUniqKmer", "entropy Filter cut off, exclusive, will only keep kmers above this entropy level");


  setUp.finishSetUp(std::cout);

	njh::sys::requireExternalProgramThrow("bowtie2");
	njh::sys::requireExternalProgramThrow("samtools");

	PrimersAndMids ids(pars.primersFile);

	if(ids.getTargets().empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error in reading in target primers file " << pars.primersFile << "\n";
		ss << "Make sure there is a line that starts with target in file" << "\n";
		throw std::runtime_error{ss.str()};
	}
	ids.initPrimerDeterminator();

	extractBetweenSeqs(ids, pars);

	setUp.startARunLog(pars.outputDirPars.dirName_.string());


	auto forSeekDeepDir = njh::files::make_path(pars.outputDirPars.dirName_, "forSeekDeep");

	njh::files::makeDir(njh::files::MkdirPar{forSeekDeepDir});
	auto refSeqsDir = njh::files::make_path(forSeekDeepDir, "refSeqs");
	njh::files::makeDir(njh::files::MkdirPar{refSeqsDir});
	OutOptions lenCutOffsOpts(njh::files::make_path(forSeekDeepDir, "lenCutOffs.txt"));
	OutputStream lenCutOffsOut(lenCutOffsOpts);
	lenCutOffsOut << "target\tminlen\tmaxlen" << "\n";

	OutOptions overlapStatusOpts(njh::files::make_path(forSeekDeepDir, "overlapStatuses.txt"));
	OutputStream overlapStatusOut(overlapStatusOpts);
	overlapStatusOut << "target\tstatus" << "\n";
	for(const auto & tar : ids.getTargets()){
		auto primersRemovedFnp = njh::files::make_path(pars.outputDirPars.dirName_, tar, tar + "_primersRemoved.fasta");
		auto extractedSeqsFnp = njh::files::make_path(pars.outputDirPars.dirName_, tar, tar + ".fasta");
		auto primersRemovedFinalFnp = njh::files::make_path(refSeqsDir, tar + ".fasta");
		if(bfs::exists(primersRemovedFnp)){
			{
				auto finalSeqOpts = SeqIOOptions::genFastaInOut(primersRemovedFnp, primersRemovedFinalFnp);
				SeqIO reader(finalSeqOpts);
				reader.openIn();
				reader.openOut();
				seqInfo seq;
				while(reader.readNextRead(seq)){
					reader.write(seq);
				}
			}
			{
				std::vector<uint32_t> readLengths;
				SeqInput reader(SeqIOOptions::genFastaIn(extractedSeqsFnp));
				reader.openIn();
				seqInfo seq;
				while(reader.readNextRead(seq)){
					readLengths.emplace_back(len(seq));
				}
				auto minlen = vectorMinimum(readLengths);
				auto maxlen = vectorMaximum(readLengths);
				lenCutOffsOut << tar
						<< "\t" << (minlen > pars.minLenCutOffSizeExpand ? minlen - pars.minLenCutOffSizeExpand : 0)
						<< "\t" << maxlen + pars.maxLenCutOffSizeExpand << std::endl;
				uint32_t finalMaxSize = maxlen + pars.barcodeSize;
				uint32_t finalMinSize = minlen + pars.barcodeSize;

				uint32_t maxInsertSize = 2 * pars.pairedEndLength - pars.minOverlap;

				std::string status;
				std::set<std::string> statuses;
				if(finalMaxSize > maxInsertSize){
					statuses.emplace("NoOverLap");
					writeMateRefSeqs(SeqInput::getSeqVec<seqInfo>(SeqIOOptions::genFastaIn(primersRemovedFnp)),
							njh::mapAt(ids.pDeterminator_->primers_, tar),
							pars.pairedEndLength,
							refSeqsDir);
				} else {
					if(finalMaxSize >= pars.pairedEndLength){
						statuses.emplace("R1EndsInR2");
					}
					if(finalMinSize < pars.pairedEndLength){
						statuses.emplace("R1BeginsInR2");
					}

					if((finalMaxSize >= pars.pairedEndLength && finalMinSize < pars.pairedEndLength) ||
						(uAbsdiff(finalMaxSize, pars.pairedEndLength) < 10 || uAbsdiff(finalMinSize, pars.pairedEndLength) < 10)) {
						//add PerfectOverlap as a possible overlap status if reference seqs are above and below the expected paired end reads
						//or if the min or max size is within 10 bases of the paired end
						statuses.emplace("PerfectOverlap");
					}
				}
				overlapStatusOut << tar << "\t" << njh::conToStr(statuses, ",") << std::endl;
			}
		} else {
			std::cerr << "Warning, no sequences extracted for " << tar << std::endl;
		}
	}

  {

    KmerGatherer kGather(countPars);

    std::unordered_map<std::string, std::set<std::string>> fastasForSet;
    for(const auto & tar : ids.getTargets()){
      auto fastaFnp = njh::files::make_path(refSeqsDir, tar + ".fasta");
      if(bfs::exists(fastaFnp)){
				fastasForSet[tar].emplace(fastaFnp.string());
      }
    }
    std::vector<bfs::path> fastaFiles;
    for(const auto & seqSet : fastasForSet){
      for(const auto & fnp : seqSet.second){
				fastaFiles.emplace_back(fnp);
      }
    }
    std::map<std::string, std::set<uint64_t>> kmersPerSet;
    {
      auto allKmers = kGather.getFilteredHashedKmerCollectionsFromFastas(fastaFiles);
      setUp.rLog_.logCurrentTime("condense");
      setUp.rLog_.runLogFile_.flush();
      kmersPerSet = KmerGatherer::condenseCollections(allKmers, fastasForSet);
    }
    setUp.rLog_.logCurrentTime("compare");
    setUp.rLog_.runLogFile_.flush();

		{
    	OutputStream out(njh::files::make_path(forSeekDeepDir, "allKmers.tab.txt.gz"));
    	OutputStream outInfo(njh::files::make_path(forSeekDeepDir, "allKmersCounts.tsv"));
    	outInfo << "target\tKmerCount" << std::endl;
    	for(const auto & kmersForSet : kmersPerSet){
    		outInfo << kmersForSet.first << "\t" << kmersForSet.second.size() << std::endl;
    		KmerCollectionIO::writeHashedCollection(out, kmersForSet.first, kmersForSet.second, countPars.kmerLength_);
    	}
		}

    auto uniqueKmersFinal = KmerGatherer::filterToKmersUniqueToEachCollection(kmersPerSet);

    {
    	OutputStream out(njh::files::make_path(forSeekDeepDir, "uniqueKmers.tab.txt.gz"));
    	OutputStream outInfo(njh::files::make_path(forSeekDeepDir, "uniqueKmersCounts.tsv"));
    	outInfo << "target\tuniqueKmerCount" << std::endl;
    	for(const auto & kmersForSet : uniqueKmersFinal){
    		outInfo << kmersForSet.first << "\t" << kmersForSet.second.size() << std::endl;
    		KmerCollectionIO::writeHashedCollection(out, kmersForSet.first, kmersForSet.second, countPars.kmerLength_);
    	}
    }
  }

	return 0;
}


} // namespace njhseq

