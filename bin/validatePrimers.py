import multiprocessing, os, subprocess
from typing import Generator
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from bin.Clock import Clock
from bin.Parameters import Parameters
from bin.Primer import Primer
from bin.Product import Product

# global constants
__KEY_SEP = "|"
__ROW_SEP = "\t"


def __makeFastaFile(params:Parameters) -> None:
    OUT_FORMAT = "fasta"
    contig:SeqRecord
    
    if os.path.exists(params.allContigsFna):
        os.remove(params.allContigsFna)
    
    with open(params.allContigsFna, 'a') as fh:
        for fn in params.ingroupFns + params.outgroupFns:
            for contig in SeqIO.parse(fn, params.format):
                SeqIO.write(SeqRecord(contig.seq, contig.id, '', ''), fh, OUT_FORMAT)


def __makeQueryString(pairs:list[tuple[Primer,Primer]]) -> str:
    out = ""
    for pair in pairs:
        fwd,rev = map(str, pair)
        key = __KEY_SEP.join((fwd,rev))
        out += __ROW_SEP.join((key,fwd,rev)) + "\n"
    return out


def __runOnePcr(allContigsFna:str, query:str, minGood:int, minPerfect:int, tileSize:int) -> dict[tuple[str,str],set[tuple[str,int]]]:
    CMD = 'isPcr'
    ARGS = ['stdin', 'stdout', '-out=bed']
    GOOD = '-minGood='
    PERF = '-minPerfect='
    TILE = '-tileSize='
    EMPTY = ['']
    
    out = dict()
    cmd = [CMD, allContigsFna]
    cmd.extend(ARGS)
    cmd.append(GOOD + str(minGood))
    cmd.append(PERF + str(minPerfect))
    cmd.append(TILE + str(tileSize))
    
    results = subprocess.run(cmd, input=query.encode(), capture_output=True, check=True)
    results = map(lambda x: x.split(__ROW_SEP), results.stdout.decode().split('\n'))
    results = [x for x in results if x != EMPTY]
    
    for res in results:
        contig = res[0]
        size = abs(int(res[1]) - int(res[2]))
        pair = tuple(res[3].split(__KEY_SEP))
        
        out[pair] = out.get(pair, set())
        out[pair].add((contig, size))
    
    return out


def __runAllPcrs(params:Parameters, pairs:list[tuple[Primer,Primer]]) -> dict[tuple[str,str],set[tuple[str,int]]]:
    def genArgs() -> Generator[tuple[str,str],None,None]:
        MAX_CHUNK = 2000
        numPairs = len(pairs)
        chunk = min((MAX_CHUNK, numPairs // params.numThreads)) if params.numThreads > 0 else MAX_CHUNK
        chunk = max(1, chunk)
        start = 0
        end = chunk
        
        while start <= numPairs:
            query = __makeQueryString(pairs[start:end])
            start = end
            end += chunk
            yield (params.allContigsFna, query, params.isPcr_minGood, params.isPcr_minPerfect, params.isPcr_tileSize)
    
    pool = multiprocessing.Pool(params.numThreads)
    results = pool.starmap(__runOnePcr, genArgs())
    pool.close()
    pool.join()
    
    return {k:v for r in results for k,v in r.items()}


def __filterPairs(pairs:dict[tuple[Primer,Primer],dict[str,Product]], pcrs:dict[tuple[str,str],set[tuple[str,int]]]) -> None:
    for pair, observed in list(pcrs.items()):
        if pair not in pairs:
            continue
        expected = {(x.contig, x.size) for x in pairs[pair].values() if x.contig != 'NA'}
        if expected != observed:
            del pairs[pair]


def _validatePrimerPairs(params:Parameters, pairs:dict[tuple[Primer,Primer],dict[str,Product]]) -> None:
    MSG_1 = 'validating primer pairs with isPcr'
    ERR_MSG = 'failed to find valid primer pairs'
    
    clock = Clock()
    params.log.rename(_validatePrimerPairs.__name__)
    
    clock.printStart(MSG_1)
    params.log.info(MSG_1)
    
    __makeFastaFile(params)
    pcrs = __runAllPcrs(params, list(pairs.keys()))
    __filterPairs(pairs, pcrs)
    
    clock.printDone()
    params.log.info(f"done {clock.getTimeString()}")
    
    if len(pairs) == 0:
        params.log.error(ERR_MSG)
        raise RuntimeError(ERR_MSG)