import math, multiprocessing, os, primer3
from itertools import combinations
from typing import Generator, Union
from Bio.Seq import Seq
from bin.Parameters import Parameters
from bin.Primer import Primer
from bin.Product import Product


def __reduceBinSize(bins:dict[str,dict[int,list[Primer]]]) -> None:
    for contig in bins.keys():
        for binNum in bins[contig].keys():
            lengths = dict()
            for primer in bins[contig][binNum]:
                lengths[len(primer)] = lengths.get(len(primer), list())
                lengths[len(primer)].append(primer)

            for small,big in combinations(sorted(lengths.keys()), 2):
                for p1 in lengths[small]:
                    for p2 in lengths[big]:
                        if p1.seq in p2.seq:
                            bins[contig][binNum].remove(p1)
                            lengths[small].remove(p1)
                            break


def __binCandidateKmers(candidates:dict[str,list[Primer]], maxBinSize:int, isFirstGenome=False) -> dict[str,dict[int,list[Primer]]]:
    out = dict()
    
    for contig in candidates.keys():
        currentBin = 0
        prevEnd = None
        binStart = 0
        out[contig] = dict()
        
        for cand in candidates[contig]:
            if cand.strand == Primer.MINUS:
                cand = cand.reverseComplement()
            
            curStart = cand.start
            curEnd = cand.end
            binLen = curEnd - binStart
            
            if prevEnd is None:
                out[contig][currentBin] = [cand]
                prevEnd = curEnd
                binStart = curStart
            elif curStart < prevEnd and binLen <= maxBinSize:
                prevEnd = curEnd
                out[contig][currentBin].append(cand)
            else:
                prevEnd = curEnd
                binStart = curStart
                currentBin += 1
                out[contig][currentBin] = [cand]
    
    if isFirstGenome:
        __reduceBinSize(out)
    
    return out


def __getBinPairs(binned:dict[str,dict[int,list[Primer]]], minPrimerLen:int, minProdLen:int, maxProdLen:int) -> list[tuple[str,int,int]]:
    out = list()
    for contig in binned.keys():
        sortedBins = sorted(binned[contig].keys(), key=lambda x: min(binned[contig][x][0].start, binned[contig][x][0].end))
        
        for idx in range(len(sortedBins)-1):
            bin1 = binned[contig][sortedBins[idx]]
            for jdx in range(idx+1, len(sortedBins)):
                bin2 = binned[contig][sortedBins[jdx]]
                
                smallest = (bin2[0].start + minPrimerLen) - (bin1[-1].end - minPrimerLen)
                largest = bin2[-1].end - bin1[0].start
    
                if smallest > maxProdLen:
                    break
                elif largest < minProdLen:
                    continue
                else:
                    out.append((contig, sortedBins[idx], sortedBins[jdx]))
    return out


def _formsDimers(fwd:str, rev:str, fwdTm:float, revTm:float, mvConc:float, dvConc:float, \
                 dntpConc:float, dnaConc:float, tempC:float, maxLoop:int, tempTolerance:float) -> tuple[bool, float]:
    dimerTm = primer3.calc_heterodimer_tm(fwd, rev, mv_conc=mvConc, dv_conc=dvConc, dntp_conc=dntpConc, dna_conc=dnaConc, temp_c=tempC, max_loop=maxLoop)
    highEnough = dimerTm >= (min(fwdTm, revTm) - tempTolerance)
    return highEnough, dimerTm


def __isPairSuitable(fwd:Primer, rev:Primer, minPcr:int, maxPcr:int, maxTmDiff:float) -> tuple[bool,int]:
    pcrLen = (rev.end - fwd.start + 1)
    if not minPcr <= pcrLen <= maxPcr: return False, pcrLen
    if not abs(fwd.Tm - rev.Tm) <= maxTmDiff: return False, pcrLen
    return True, pcrLen


def __evaluateOnePair(fwd:str, rev:str, binPair:str, fTm:float, rTm:float, mvConc:float, dvConc:float, \
                      dntpConc:float, dnaConc:float, tempC:float, maxLoop:int, tempTolerance:float) -> Union[tuple[str, float],None]:
    forms, dimerTm = _formsDimers(fwd, rev, fTm, rTm, mvConc, dvConc, dntpConc, dnaConc, tempC, maxLoop, tempTolerance)
    if not forms: return binPair, dimerTm


def __getCandidatePrimerPairs(binPairs:list[tuple[str,int,int]], bins:dict[str,dict[int,list[Primer]]], params:Parameters) -> list[tuple[Primer,Primer,Product]]:
    FWD = 'forward'
    REV = 'reverse'
    GC = {"G", "C"}
    
    def isThreePrimeGc(primer:Primer, direction:str=FWD) -> bool:
        if direction == FWD:
            return primer.seq[-1] in GC
        if direction == REV:
            return primer.seq[0] in GC
    
    def generateArgs() -> Generator[tuple[str, str, float, float, str],None,None]:
        for contig,num1,num2 in binPairs:
            found = False
            bin1 = bins[contig][num1]
            bin2 = bins[contig][num2]
            
            for idx,fwd in enumerate(bin1):
                if isThreePrimeGc(fwd):
                    for jdx,rev in enumerate(bin2):
                        if isThreePrimeGc(rev, REV):
                            suitable, pcrLen = __isPairSuitable(fwd, rev, params.minPcr, params.maxPcr, params.maxTmDiff)
                            
                            if suitable:
                                binPair = str((contig, num1, num2))
                                lookup[binPair] = (idx, jdx, pcrLen)
                                
                                yield (str(fwd), str(rev.reverseComplement()), binPair, fwd.Tm, rev.Tm,
                                       params.p3_mvConc, params.p3_dvConc, params.p3_dntpConc, params.p3_dnaConc,
                                       params.p3_tempC, params.p3_maxLoop, params.tempTolerance)
                                found = True
                                break
                    if found:
                        break
    
    out = list()
    lookup = dict()
    
    pool = multiprocessing.Pool(params.numThreads)
    results = pool.starmap(__evaluateOnePair, generateArgs())
    pool.close()
    pool.join()
    
    for pair, dimerTm in [r for r in results if r is not None]:
        contig, fbin, rbin = eval(pair)
        idx, jdx, pcrLen = lookup[pair]
        fwd:Primer = bins[contig][fbin][idx]
        rev:Primer = bins[contig][rbin][jdx]
        rev = rev.reverseComplement()
        out.append((fwd, rev, Product(contig, pcrLen, fbin, rbin, dimerTm, fwd.start, fwd.end, fwd.strand, rev.start, rev.end, rev.strand)))
    
    return out


def __restructureCandidateKmerData(candidates:dict[str,list[Primer]]) -> dict[Seq,Primer]:
    out = dict()
    for primers in candidates.values():
        for primer in primers:
            out[primer.seq] = primer
    return out


def __getAllSharedPrimerPairs(firstName:str, candidateKmers:dict[str,dict[str,list[Primer]]], candidatePairs:list[tuple[Primer,Primer,Product]], params:Parameters) -> dict[tuple[Primer,Primer],dict[str,Product]]:
    TEMP_BIN = -1
    k1:Primer
    k2:Primer
    out = dict()
    allowedLengths = range(params.minPcr, params.maxPcr+1)
    
    remaining = set(candidateKmers.keys())
    remaining.discard(firstName)

    kmers = dict()
    for name in remaining:
        kmers[name] = __restructureCandidateKmerData(candidateKmers[name])
        
    for p1,p2,product in candidatePairs:
        out[(p1,p2)] = dict()
        out[(p1,p2)][firstName] = product
        
        for name in remaining:
            try:
                k1:Primer = kmers[name][p1.seq]
                k1_rev = False
                k1.hairpinTm = p1.hairpinTm
                k1.rcHairpin = p1.rcHairpin
                k1.homodimerTm = p1.homodimerTm
                k1.rcHomodimer = p1.rcHomodimer
            except KeyError:
                if p1.seq.reverse_complement() in kmers[name]:
                    k1 = kmers[name][p1.seq.reverse_complement()]
                    k1_rev = True
                    k1.hairpinTm = p1.rcHairpin
                    k1.rcHairpin = p1.hairpinTm
                    k1.homodimerTm = p1.rcHomodimer
                    k1.rcHomodimer = p1.homodimerTm
                else:
                    continue
            
            try:
                k2 = kmers[name][p2.seq]
                k2_rev = False
                k2.hairpinTm = p2.hairpinTm
                k2.rcHairpin = p2.rcHairpin
                k2.homodimerTm = p2.homodimerTm
                k2.rcHomodimer = p2.rcHomodimer
            except KeyError:
                if p2.seq.reverse_complement() in kmers[name]:
                    k2 = kmers[name][p2.seq.reverse_complement()]
                    k2_rev = True
                    k2.hairpinTm = p2.rcHairpin
                    k2.rcHairpin = p2.hairpinTm
                    k2.homodimerTm = p2.rcHomodimer
                    k2.rcHomodimer = p2.homodimerTm
                else:
                    continue
            
            if k1.contig == k2.contig:
                if k1_rev != k2_rev:
                    if k1.start < k2.start:
                        fwd = k1
                        rev = k2
                    else:
                        fwd = k2
                        rev = k1
                    
                    if fwd.strand == rev.strand:
                        if fwd.strand == Primer.MINUS:
                            fwd = fwd.reverseComplement()
                            rev = rev.reverseComplement()
                        
                        length = rev.end - fwd.start + 1
                        if length in allowedLengths:
                            k2 = k2.reverseComplement()
                            out[(p1,p2)][name] = Product(k1.contig, length, TEMP_BIN, TEMP_BIN, product.dimerTm, k1.start, k1.end, k1.strand, k2.start, k2.end, k2.strand)

    # Remove primer pairs failing the min_dataset_coverage threshold across ingroup genomes
    minGenomes = math.ceil(params.minDatasetCoverage * len(params.ingroupFns))
    for pair in set(out.keys()):
        if len(out[pair]) < minGenomes:
            del out[pair]
    
    return out


def __updateBinsForUnprocessedGenomes(name:str, maxBinSize:int, kmers:dict[str,list[Primer]], pairs:dict[tuple[Primer,Primer],dict[str,Product]]) -> None:
    binned = __binCandidateKmers(kmers, maxBinSize)
    
    primerToBin = dict()
    for contig in binned.keys():
        for bin in binned[contig].keys():
            for primer in binned[contig][bin]:
                primerToBin[primer] = (contig, bin)
    
    for fwd,rev in pairs.keys():
        if name not in pairs[(fwd,rev)]:
            continue
            
        try:
            contig, fbin = primerToBin[fwd]
            contig, rbin = primerToBin[rev.reverseComplement()]
        except KeyError:
            try:
                contig, fbin = primerToBin[fwd.reverseComplement()]
                contig, rbin = primerToBin[rev]
            except KeyError:
                continue
        
        pairs[(fwd,rev)][name].fbin = fbin
        pairs[(fwd,rev)][name].rbin = rbin


def _getPrimerPairs(candidateKmers:dict[str,dict[str,list[Primer]]], params:Parameters) -> dict[tuple[Primer,Primer],dict[str,Product]]:
    ERR_MSG_1 = "could not identify suitable primer pairs from the candidate kmers"
    ERR_MSG_2 = "could not identify primer pairs meeting dataset coverage threshold"
    
    # Pick the genome with the highest candidate kmer count as the seed genome
    firstName = max(candidateKmers.keys(), key=lambda g: sum(len(v) for v in candidateKmers[g].values()))
    
    binnedCandidateKmers = __binCandidateKmers(candidateKmers[firstName], params.maxBinSize, isFirstGenome=True)
    binPairs = __getBinPairs(binnedCandidateKmers, params.minLen, params.minPcr, params.maxPcr)
    candidatePairs = __getCandidatePrimerPairs(binPairs, binnedCandidateKmers, params)
    
    if candidatePairs == []:
        params.log.rename(_getPrimerPairs.__name__)
        params.log.error(ERR_MSG_1)
        raise RuntimeError(ERR_MSG_1)
    
    pairs = __getAllSharedPrimerPairs(firstName, candidateKmers, candidatePairs, params)
    
    if pairs == dict():
        params.log.rename(_getPrimerPairs.__name__)
        params.log.error(ERR_MSG_2)
        raise RuntimeError(ERR_MSG_2)
    
    unprocessed = set(candidateKmers.keys()).difference({firstName})
    for name in unprocessed:
        __updateBinsForUnprocessedGenomes(name, params.maxBinSize, candidateKmers[name], pairs)
    
    return pairs