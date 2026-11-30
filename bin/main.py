import os, shutil
from typing import Generator
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from bin.Clock import Clock
from bin.Parameters import Parameters
from bin.Primer import Primer
from bin.Product import Product
from bin.getCandidateKmers import _getAllCandidateKmers
from bin.getPrimerPairs import _getPrimerPairs
from bin.removeOutgroupPrimers import _removeOutgroupPrimers
from bin.sortPrimerPairs import _sortPairs
from bin.validatePrimers import _validatePrimerPairs

__version__ = "1.6.0"
__author__ = "Joseph S. Wirth"
__FWD = 'f'
__REV = 'r'


def __getCheckpoint(params:Parameters) -> tuple[bool,bool,bool,bool,bool]:
    sharedExists = os.path.exists(params.pickles[Parameters._SHARED])
    candidExists = os.path.exists(params.pickles[Parameters._CAND])
    unfiltExists = os.path.exists(params.pickles[Parameters._PAIR_1])
    filterExists = os.path.exists(params.pickles[Parameters._PAIR_2])
    validsExists = os.path.exists(params.pickles[Parameters._PAIR_3])
    
    return sharedExists, candidExists, unfiltExists, filterExists, validsExists


def __readSequenceData(seqFiles:list[str], frmt:str) -> dict[str, Generator[SeqRecord,None,None]]:
    out = dict()
    for fn in seqFiles:
        name = os.path.basename(fn)
        out[name] = SeqIO.parse(fn, frmt)
    return out


def __getCandidates(params:Parameters, sharedExists:bool, clock:Clock) -> dict[str,dict[str,list[Primer]]]:
    MSG_1A = f"identifying kmers suitable for use as primers in at least {params.minDatasetCoverage * 100:.1f}% of "
    MSG_1B = " ingroup genome sequences"
    
    params.log.rename(__getCandidates.__name__)
    
    params.log.info(f"{MSG_1A}{len(params.ingroupFns)}{MSG_1B}")
    clock.printStart(f"{MSG_1A}{len(params.ingroupFns)}{MSG_1B}", end='\n', spin=False)
    
    candidateKmers = _getAllCandidateKmers(params, sharedExists)
    
    clock.printDone()
    params.log.rename(__getCandidates.__name__)
    params.log.info(f"done {clock.getTimeString()}")
    
    return candidateKmers


def __getUnfilteredPairs(params:Parameters, candidateKmers:dict[str,dict[str,list[Primer]]], clock:Clock) -> dict[tuple[Primer,Primer],dict[str,Product]]:
    MSG_1  = "identifying pairs of primers matching dataset coverage threshold"
    MSG_2A = "    identified "
    MSG_2B = " primer pairs meeting coverage threshold"
    
    params.log.rename(__getUnfilteredPairs.__name__)
    
    params.log.info(MSG_1)
    clock.printStart(MSG_1)
    pairs = _getPrimerPairs(candidateKmers, params)
    clock.printDone()
    params.log.info(f"done {clock.getTimeString()}")
    
    print(f"{MSG_2A}{len(pairs)}{MSG_2B}")
    params.log.info(f"{MSG_2A}{len(pairs)}{MSG_2B}")
    
    params.dumpObj(pairs, params.pickles[Parameters._PAIR_1], "unfiltered pairs", prefix=" "*4)
    
    return pairs


def __removeOutgroup(params:Parameters, pairs:dict[tuple[Primer,Primer],dict[str,Product]]) -> None:
    GAP = " "*4
    MSG_1A = "removed "
    MSG_1B = " pairs present in the outgroup ("
    MSG_1C = " pairs remaining)"
    
    params.log.rename(__removeOutgroup.__name__)
    
    if params.outgroupFns != []:
        outgroupSeqs = __readSequenceData(params.outgroupFns, params.format)
        startingNum = len(pairs)
        
        _removeOutgroupPrimers(outgroupSeqs, pairs, params)
        
        params.log.rename(__removeOutgroup.__name__)
        finalNum = len(pairs)
        print(f"{GAP}{MSG_1A}{startingNum - finalNum}{MSG_1B}{finalNum}{MSG_1C}")
        params.log.info(f"{GAP}{MSG_1A}{startingNum - finalNum}{MSG_1B}{finalNum}{MSG_1C}")
        
        params.dumpObj(pairs, params.pickles[Parameters._PAIR_2], "filtered pairs", prefix=GAP)


def __validatePairs(params:Parameters, pairs:dict[tuple[Primer,Primer],dict[str,Product]]) -> None:
    GAP = ' '*4
    MSG_1A = 'removed '
    MSG_1B = ' pairs not validated by isPcr ('
    MSG_1C = ' pairs remaining)'
    
    startingNum = len(pairs)
    _validatePrimerPairs(params, pairs)
    
    params.log.rename(__validatePairs.__name__)
    finalNum = len(pairs)
    print(f'{GAP}{MSG_1A}{startingNum - finalNum}{MSG_1B}{finalNum}{MSG_1C}')
    params.log.info(f'{GAP}{MSG_1A}{startingNum - finalNum}{MSG_1B}{finalNum}{MSG_1C}')
    
    params.dumpObj(pairs, params.pickles[Parameters._PAIR_3], "validated pairs", prefix=GAP)


def __generateBedRows(num:int, primer:Primer, products:dict[str,Product], ingroup:set[str], which:str) -> Generator[str,None,None]:
    SEP = "\t"
    
    for name in ingroup:
        if name not in products:
            continue
            
        if which == __FWD:
            start  = min(products[name].fStart, products[name].fEnd)
            end    = max(products[name].fStart, products[name].fEnd)
            strand = products[name].fStrand
        elif which == __REV:
            start  = min(products[name].rStart, products[name].rEnd)
            end    = max(products[name].rStart, products[name].rEnd)
            strand = products[name].rStrand
        
        end += 1
        yield SEP.join((products[name].contig, str(start), str(end), str(primer), str(num), strand)) + "\n"


def __writeBedFile(fn:str, pairs:dict[tuple[Primer,Primer],dict[str,Product]], sortOrder:list[tuple[Primer,Primer]], ingroup:set[str]) -> None:
    with open(fn, 'w') as fh:
        for num,(fwd,rev) in enumerate(sortOrder):
            for row in __generateBedRows(num, fwd, pairs[(fwd,rev)], ingroup, __FWD):
                fh.write(row)
            for row in __generateBedRows(num, rev, pairs[(fwd,rev)], ingroup, __REV):
                fh.write(row)


def __writePrimerPairs(params:Parameters, pairs:dict[tuple[Primer,Primer],dict[str,Product]], clock:Clock) -> None:
    MSG_1  = "sorting primer pairs"
    MSG_2A = "writing "
    MSG_2B = " primer pairs to "
    MSG_3B = " primers to "
    
    EOL = "\n"
    SEP = "\t"
    NUM_DEC = 1
    
    def getHeaders(names) -> list[str]:
        HEADERS = ('fwd_seq', 'fwd_Tm', 'fwd_GC', 'rev_seq', 'rev_Tm', 'rev_GC')
        CONTIG = "_contig"
        LENGTH = "_length"
        
        headers = list(HEADERS)
        for name in names:
            headers.append(name + CONTIG)
            headers.append(name + LENGTH)
        return headers
    
    params.log.rename(__writePrimerPairs.__name__)
    params.log.info(MSG_1)
    clock.printStart(MSG_1)
    
    names = [os.path.basename(fn) for fn in params.ingroupFns]
    headers = getHeaders(names)
    
    sortedPairs = _sortPairs(params, pairs)
    
    clock.printDone()
    params.log.info(f"{MSG_2A}{len(pairs)}{MSG_2B}'{os.path.relpath(params.resultsFn)}'")
    clock.printStart(f"{MSG_2A}{len(pairs)}{MSG_2B}'{os.path.relpath(params.resultsFn)}'")
    
    with open(params.resultsFn, 'w') as fh:
        fh.write(SEP.join(headers) + EOL)
        fh.flush()
        
        for fwd,rev in sortedPairs:
            row = [fwd.seq,
                   round(fwd.Tm, NUM_DEC),
                   round(fwd.gcPer, NUM_DEC),
                   rev.seq,
                   round(rev.Tm, NUM_DEC),
                   round(rev.gcPer, NUM_DEC)]
            
            for name in names:
                if name in pairs[(fwd,rev)]:
                    row.append(pairs[(fwd,rev)][name].contig)
                    row.append(pairs[(fwd,rev)][name].size)
                else:
                    row.append("NA")
                    row.append("NA")
            
            fh.write(f"{SEP.join(map(str, row))}{EOL}")
            fh.flush()
    
    clock.printDone()
    params.log.info(f"done {clock.getTimeString()}")
    
    numPrimers = len({primer for pair in pairs.keys() for primer in pair})
    params.log.info(f"{MSG_2A}{numPrimers}{MSG_3B}'{os.path.relpath(params.bedFn)}'")
    clock.printStart(f"{MSG_2A}{numPrimers}{MSG_3B}'{os.path.relpath(params.bedFn)}'")
    
    __writeBedFile(params.bedFn, pairs, sortedPairs, set(names))
    
    clock.printDone()
    params.log.info(f"done {clock.getTimeString()}")


def __removeIntermediateFiles(params:Parameters) -> None:
    shutil.rmtree(os.path.dirname(params.allContigsFna))


def _runner(params:Parameters) -> None:
    MSG = 'total runtime: '
    
    totalClock = Clock()
    clock = Clock()
    params.log.rename(_runner.__name__)
    
    checkpoints = __getCheckpoint(params)
    sharedExists, candExists, unfiltExists, filtExists, validExists = checkpoints
    
    if not any(checkpoints):
        params.dumpObj(params, params.pickles[Parameters._PARAMS], 'Parameters')
    
    if validExists:
        pairs = params.loadObj(params.pickles[Parameters._PAIR_3])
        __writePrimerPairs(params, pairs, clock)
    elif filtExists:
        pairs = params.loadObj(params.pickles[Parameters._PAIR_2])
        __validatePairs(params, pairs)
        __writePrimerPairs(params, pairs, clock)
    elif unfiltExists:
        pairs = params.loadObj(params.pickles[Parameters._PAIR_1])
        __removeOutgroup(params, pairs)
        __validatePairs(params, pairs)
        __writePrimerPairs(params, pairs, clock)
    elif candExists:
        candidateKmers = params.loadObj(params.pickles[Parameters._CAND])
        pairs = __getUnfilteredPairs(params, candidateKmers, clock)
        del candidateKmers
        __removeOutgroup(params, pairs)
        __validatePairs(params, pairs)
        __writePrimerPairs(params, pairs, clock)
    else:
        candidateKmers = __getCandidates(params, sharedExists, clock)
        pairs = __getUnfilteredPairs(params, candidateKmers, clock)
        del candidateKmers
        __removeOutgroup(params, pairs)
        __validatePairs(params, pairs)
        __writePrimerPairs(params, pairs, clock)
    
    params.log.rename(_runner.__name__)
    
    if not params.keepIntermediateFiles:
        __removeIntermediateFiles(params)
    
    print(f"\n{MSG}{totalClock.getTimeString()}\n")
    params.log.info(f"{MSG}{totalClock.getTimeString()}\n\n")


def main() -> None:
    params = Parameters(__author__, __version__)
    
    if not params.helpRequested:
        try:
            params.log.rename(__name__)
            params.logRunDetails()
            _runner(params)
        except Exception as e:
            params.log.critical(e)
            Clock._killWheel()
            raise Exception(e)