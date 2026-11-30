import math
import multiprocessing, os, primer3
from collections import Counter
from typing import Generator
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from ahocorasick import Automaton
from khmer import Countgraph
from bin.Clock import Clock
from bin.Parameters import Parameters
from bin.Primer import Primer

# global constant
__JUNCTION_CHAR = "~"


def __getAllowedKmers(fwd:str, rev:str, k:int, first:bool, name:str) -> tuple[str,set[str]]:
    def isOneEndGc(seq:str) -> bool:
        GC = {"G", "C", 'g', 'c'}
        return seq[-1] in GC or seq[0] in GC
    
    def appearsOnce(seq:str, kh:Countgraph) -> bool:
        return kh.get(seq) == 1
    
    def atJunction(seq:str) -> bool:
        return __JUNCTION_CHAR in seq
    
    fkh = Countgraph(k, 1e7, 1)
    rkh = Countgraph(k, 1e7, 1)
    
    fkh.consume(fwd)
    rkh.consume(rev)
    
    out    = {x for x in fkh.get_kmers(fwd) if isOneEndGc(x) and appearsOnce(x, fkh) and not atJunction(x)}
    rKmers = {x for x in rkh.get_kmers(rev) if isOneEndGc(x) and appearsOnce(x, rkh) and not atJunction(x)}
    
    if first:
        out.difference_update(rKmers)
    else:
        out.symmetric_difference_update(rKmers)
    
    return name, out


def __getAllAllowedKmers(params:Parameters) -> Automaton:
    MSG = " shared kmers after processing "
    
    def generateArgs() -> Generator[tuple[str,str,int,bool,str],None,None]:
        firstGenome = True
        rec:SeqRecord
        
        for fn in params.ingroupFns:
            fwd = list()
            rev = list()
            for rec in SeqIO.parse(fn, params.format):
                fwd.append(str(rec.seq))
                rev.append(str(rec.seq.reverse_complement()))
            
            fwd = (__JUNCTION_CHAR * params.maxLen).join(fwd)
            rev = (__JUNCTION_CHAR * params.maxLen).join(rev)
            
            for k in range(params.minLen, params.maxLen+1):
                yield (fwd, rev, k, firstGenome, os.path.basename(fn))
            
            firstGenome = False
    
    out = Automaton()
    
    pool = multiprocessing.Pool(params.numThreads)
    allowed = pool.starmap(__getAllowedKmers, generateArgs())
    pool.close()
    pool.join()
    
    # Group kmers by length and count frequency across genomes
    counts_by_k = dict()
    for name, a in allowed:
        if a:
            k = len(next(iter(a)))
            if k not in counts_by_k:
                counts_by_k[k] = Counter()
            counts_by_k[k].update(a)
    
    # Calculate required genome count based on min_dataset_coverage
    minGenomes = math.ceil(params.minDatasetCoverage * len(params.ingroupFns))
    
    # Populate Automaton with kmers meeting threshold
    for k, counter in counts_by_k.items():
        for kmer, count in counter.items():
            if count >= minGenomes:
                out.add_word(kmer, kmer)
    
    out.make_automaton()
    return out


def __extractKmerData(name:str, contig:str, strand:str, seq:str, allowed:Automaton, shared:dict[str,dict[str,tuple[str,int,str]]]) -> None:
    for end, kmer in allowed.iter(seq):        
        if strand == Primer.PLUS:
            start = end - len(kmer) + 1
        else:
            start = len(seq) - end - 1
        
        entry = {name: (contig, start, strand)}
        
        try:
            shared[kmer].update(entry)
        except KeyError:
            shared[kmer] = entry


def __getSharedKmers(params:Parameters) -> dict[str,dict[str,tuple[str,int,str]]]:
    contig:SeqRecord
    out = dict()
    
    allAllowed = __getAllAllowedKmers(params)
    
    for fn in params.ingroupFns:
        name = os.path.basename(fn)
        for contig in SeqIO.parse(fn, params.format):
            __extractKmerData(name, contig.id, Primer.PLUS, str(contig.seq), allAllowed, out)
            __extractKmerData(name, contig.id, Primer.MINUS, str(contig.seq.reverse_complement()), allAllowed, out)
    
    return out


def __reorganizeDataByPosition(name:str, kmers:dict[str,dict[str,tuple[str,int,str]]]) -> dict[str,dict[int,list[tuple[str,str]]]]:
    out = dict()
    
    # Safely look up kmers present in this genome
    for kmer, genome_map in kmers.items():
        if name in genome_map:
            contig, start, strand = genome_map[name]
            out[contig] = out.get(contig, dict())
            out[contig][start] = out[contig].get(start, list())
            out[contig][start].append((kmer, strand))
    
    return out


def __removeRedundantKmerGroups(positions:dict[str,dict[int,list[tuple[str,str]]]], seen:set[tuple[str]]) -> None:
    for contig in positions.keys():
        starts = list(positions[contig].keys())
        for start in starts:
            group = tuple(sorted(x[0] for x in positions[contig][start]))
            if group in seen:
                del positions[contig][start]
            else:
                seen.add(group)


def __evaluateKmersAtOnePosition(contig:str, start:int, positions:list[tuple[str,str]], minGc:float, maxGc:float, minTm:float, maxTm:float, \
                                 mvConc:float, dvConc:float, dntpConc:float, dnaConc:float, tempC:float, maxLoop:int, tempTolerance:float, repeats:Automaton) -> Primer:
    def isGcWithinRange(primer:Primer) -> bool:
        return primer.gcPer >= minGc and primer.gcPer <= maxGc

    def isTmWithinRange(primer:Primer) -> bool:
        return primer.Tm >= minTm and primer.Tm <= maxTm
    
    def noLongRepeats(primer:Primer) -> bool:
        try:
            next(iter(repeats.iter(str(primer))))
            return False
        except StopIteration:
            return True

    def noHairpins(primer:Primer) -> bool:
        primer.hairpinTm = primer3.calc_hairpin_tm(str(primer), mv_conc=mvConc, dv_conc=dvConc, dntp_conc=dntpConc, dna_conc=dnaConc, temp_c=tempC, max_loop=maxLoop)
        primer.rcHairpin = primer3.calc_hairpin_tm(str(primer.reverseComplement()), mv_conc=mvConc, dv_conc=dvConc, dntp_conc=dntpConc, dna_conc=dnaConc, temp_c=tempC, max_loop=maxLoop)
        return primer.hairpinTm < (minTm - tempTolerance) and primer.rcHairpin < (minTm - tempTolerance)

    def noHomodimers(primer:Primer) -> bool:
        primer.homodimerTm = primer3.calc_homodimer_tm(str(primer), mv_conc=mvConc, dv_conc=dvConc, dntp_conc=dntpConc, dna_conc=dnaConc, temp_c=tempC, max_loop=maxLoop)
        primer.rcHomodimer = primer3.calc_homodimer_tm(str(primer.reverseComplement()), mv_conc=mvConc, dv_conc=dvConc, dntp_conc=dntpConc, dna_conc=dnaConc, temp_c=tempC, max_loop=maxLoop)
        return primer.homodimerTm < (minTm - tempTolerance) and primer.rcHomodimer < (minTm - tempTolerance)
    
    for idx in range(len(positions)):
        seq, strand = positions[idx]
        primer = Primer(seq, contig, start, len(seq), strand)
        if isGcWithinRange(primer) and isTmWithinRange(primer):
            if noLongRepeats(primer):
                if noHairpins(primer):
                    if noHomodimers(primer):
                        return primer


def __evaluateAllKmers(kmers:dict[str,dict[int,list[tuple[str,str]]]], params:Parameters) -> list[Primer]:
    def generateArgs() -> Generator[tuple[str,int,list[tuple[str,str]],float,float,float,float],None,None]:
        repeats = Automaton()
        for ch in 'ATCG':
            repeats.add_word(ch * params.maxRepeatLen, ch)
        repeats.make_automaton()
        
        for contig in kmers.keys():
            for start in kmers[contig].keys():
                yield (contig, start, kmers[contig][start], params.minGc, params.maxGc, params.minTm, params.maxTm,
                       params.p3_mvConc, params.p3_dvConc, params.p3_dntpConc, params.p3_dnaConc, params.p3_tempC,
                       params.p3_maxLoop, params.tempTolerance, repeats)

    pool = multiprocessing.Pool(processes=params.numThreads)
    results = pool.starmap(__evaluateKmersAtOnePosition, generateArgs())
    pool.close()
    pool.join()

    return [x for x in results if x is not None]
 

def __buildOutput(kmers:dict[str,dict[str,tuple[str,int,str]]], candidates:list[Primer]) -> dict[str,dict[str,list[Primer]]]:
    out = dict()
    
    for cand in candidates:
        try:
            entry = kmers[cand.seq]
            hairpinTm = cand.hairpinTm
            rcHairpin = cand.rcHairpin
            homodimerTm = cand.homodimerTm
            rcHomodimer = cand.rcHomodimer
        except KeyError:
            entry = kmers[cand.seq.reverse_complement()]
            hairpinTm = cand.rcHairpin
            rcHairpin = cand.hairpinTm
            homodimerTm = cand.rcHomodimer
            rcHomodimer = cand.homodimerTm
        
        for name in entry.keys():
            contig, start, strand = entry[name]
            primer = Primer(cand.seq, contig, start, len(cand.seq), strand)
            primer.hairpinTm = hairpinTm
            primer.rcHairpin = rcHairpin
            primer.homodimerTm = homodimerTm
            primer.rcHomodimer = rcHomodimer
            
            out[name] = out.get(name, dict())
            out[name][contig] = out[name].get(contig, list())
            out[name][contig].append(primer)
    
    return out


def __getCandidatesForOneGenome(name:str, kmers:dict[str,dict[str,tuple[str,int,str]]], seen:set[tuple[str]], params:Parameters) -> dict[str,dict[str,list[Primer]]]:
    positions = __reorganizeDataByPosition(name, kmers)
    __removeRedundantKmerGroups(positions, seen)
    candidates = __evaluateAllKmers(positions, params)
    return __buildOutput(kmers, candidates)


def _getAllCandidateKmers(params:Parameters, sharedExists:bool) -> dict[str,dict[str,list[Primer]]]:
    GAP = " "*4
    MSG_1 = f"{GAP}getting shared ingroup kmers meeting coverage threshold"
    MSG_2A = f"{GAP}evaluating "
    MSG_2B = " kmers"
    MSG_3A = f"{GAP}identified "
    MSG_3B = " candidate kmers"
    ERR_MSG_1 = "failed to identify a set of kmers matching dataset coverage threshold"
    ERR_MSG_2 = "none of the ingroup kmers are suitable for use as a primer"
    
    clock = Clock()
    seen = set()
    out = dict()
    
    params.log.rename(_getAllCandidateKmers.__name__)
    
    if sharedExists:
        kmers = params.loadObj(params.pickles[Parameters._SHARED])
    else:
        params.log.info(MSG_1)
        clock.printStart(MSG_1)
        kmers = __getSharedKmers(params)
        clock.printDone()
        
        params.log.rename(_getAllCandidateKmers.__name__)
        params.log.info(f'{GAP}done {clock.getTimeString()}')
    
        if kmers == dict():
            params.log.error(ERR_MSG_1)
            raise RuntimeError(ERR_MSG_1)
        
        params.dumpObj(kmers, params.pickles[Parameters._SHARED], "shared kmers", prefix=GAP)
    
    clock.printStart(f'{MSG_2A}{len(kmers)}{MSG_2B}')
    params.log.info(f'{MSG_2A}{len(kmers)}{MSG_2B}')
    
    names = [os.path.basename(fn) for fn in params.ingroupFns]
    for name in names:
        candidates = __getCandidatesForOneGenome(name, kmers, seen, params)
        for genome in candidates.keys():
            out[genome] = out.get(genome, dict())
            for contig in candidates[genome].keys():
                out[genome][contig] = out[genome].get(contig, set())
                out[genome][contig].update(candidates[genome][contig])
    
    del seen
    
    unique_cand_seqs = set()
    for name in out.keys():
        for contig in out[name].keys():
            out[name][contig] = sorted(out[name][contig], key=lambda x: min(x.start, x.end))
            unique_cand_seqs.update(p.seq for p in out[name][contig])
            
    numCand = len(unique_cand_seqs)

    if numCand == 0:
        params.log.error(ERR_MSG_2)
        raise RuntimeError(ERR_MSG_2)
    
    clock.printDone()
    print(f"{MSG_3A}{numCand}{MSG_3B}")
    
    params.log.info(f'{GAP}done {clock.getTimeString()}')
    params.log.info(f'{MSG_3A}{numCand}{MSG_3B}')
    
    params.dumpObj(out, params.pickles[Parameters._CAND], "candidate kmers", prefix=GAP)

    return out