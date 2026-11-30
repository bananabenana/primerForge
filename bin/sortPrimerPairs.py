import os, numpy
from typing import Union
from bin.Primer import Primer
from bin.Product import Product
from bin.Parameters import Parameters


def __parseOutgroupProductSizes(product:Union[str,int]) -> list[int]:
    SEP = ","
    if type(product) is str:
        out = [int(x) for x in product.split(SEP)]
    elif type(product) is int:
        out = [product]
    return out


def __minDiffFromRange(intgr:int, rng:range) -> int:
    lower = abs(intgr - min(rng))
    upper = abs(intgr - max(rng))
    return min((lower, upper))


def __sortOutgroupProducts(metadata:dict[str,Product], outgroup:list[str], ingroupPcrLens:range) -> tuple[int,int]:
    outgroup = frozenset(map(os.path.basename, outgroup))
    products = [v.size for k,v in metadata.items() if k in outgroup and v.size != 0]
    
    if products == []:
        minDiff = float('inf')
    else:
        products = list(map(__parseOutgroupProductSizes, products))
        products = [y for x in products for y in x]
        minDiff = min(map(lambda x:__minDiffFromRange(x, ingroupPcrLens), products))
    
    return -minDiff, len(products)


def __getHomopolymerTemps(pair:tuple[Primer,Primer]) -> float:
    fwd,rev = pair
    return fwd.homodimerTm + rev.homodimerTm


def __getHairpinTemps(pair:tuple[Primer,Primer]) -> float:
    fwd,rev = pair
    return fwd.hairpinTm + rev.hairpinTm


def __getHeteroDimerTemp(products:dict[str,Product]) -> float:
    return next(iter(products.values())).dimerTm


def __getGcDiff(pair:tuple[Primer,Primer]) -> float:
    fwd,rev = pair
    return abs(fwd.gcPer - rev.gcPer)


def __getTmDiff(pair:tuple[Primer,Primer]) -> float:
    fwd,rev = pair
    return abs(fwd.Tm - rev.Tm)


def __sortIngroupProducts(metadata:dict[str,Product], ingroup:list[str]) -> tuple[int,float,float]:
    ingroup = frozenset(map(os.path.basename, ingroup))
    products = [prod.size for name,prod in metadata.items() if name in ingroup]
    
    # Sort primarily by higher ingroup coverage count (-num_hits)
    num_hits = len(products)
    variance = numpy.var(products) if products else float('inf')
    median = numpy.median(products) if products else 0
    
    return -num_hits, variance, -median


def _sortPairs(params:Parameters, pairs:dict[tuple[Primer,Primer],dict[str,Product]]) -> list[tuple[Primer,Primer]]:
    return sorted(pairs.keys(), key=lambda p: (__sortOutgroupProducts(pairs[p],
                                                                      params.outgroupFns,
                                                                      range(params.minPcr, params.maxPcr+1)),
                                               __sortIngroupProducts(pairs[p], params.ingroupFns),
                                               __getGcDiff(p),
                                               __getTmDiff(p),
                                               __getHeteroDimerTemp(pairs[p]),
                                               __getHomopolymerTemps(p),
                                               __getHairpinTemps(p)))