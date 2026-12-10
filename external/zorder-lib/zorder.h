/*
 * Library API for Z-Order Memory Layout (zorder-lib), Copyright (c)
 * 2015, The Regents of the University of California, through Lawrence
 * Berkeley National Laboratory. All rights reserved.
 * E. Wes Bethel, LBNL (Nov 2021 ndim-aware update)
 */

#ifndef __zorder_h
#define __zorder_h

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <sys/types.h>

typedef enum
{
    ZORDER_OK = 0x0,
    ZORDER_ERROR = 0x1
} ZOStatusEnum;

#define ZORDER_INDEXING_MACROS 1

#define ZORDER_TRACE_NONE 0
#define ZORDER_TRACE_DEBUG 0x1
#define ZORDER_TRACE ZORDER_TRACE_NONE

typedef enum
{
    ZORDER_LAYOUT = 0x1,
    AORDER_LAYOUT = 0x2
} ZOLayoutEnum;

#define POWER_OF_TWO 1

typedef struct
{
    ZOLayoutEnum layoutMethod;
    size_t src_iSize, src_jSize, src_kSize;
    int ndim;
    size_t zo_iSize, zo_jSize, zo_kSize;
    size_t zo_totalSize;
    off_t *jOffsets, *kOffsets;
    off_t *zIbits, *zJbits, *zKbits;
} ZOrderStruct;

#ifdef __cplusplus
extern "C" {
#endif

    ZOrderStruct *zoInitZOrderIndexing(size_t iSize, size_t jSize, size_t kSize, ZOLayoutEnum);
    ZOStatusEnum zoSetLayoutMethod(ZOrderStruct *zo, ZOLayoutEnum layoutMethod);
    ZOLayoutEnum zoGetLayoutMethod(const ZOrderStruct *zo);
    ZOStatusEnum zoConvertArrayOrderToZOrder(void *src, void **dst, size_t sizeOfThing, const ZOrderStruct *zo);

#if ZORDER_INDEXING_MACROS
#define zoGetIndexZOrder(zo, i, j, k) ((zo)->zKbits[(k)] | (zo)->zJbits[(j)] | (zo)->zIbits[(i)])
#define zoGetIndexArrayOrder(zo, i, j, k) ((i) + (zo)->jOffsets[(j)] + (zo)->kOffsets[(k)])
#define zoGetIndex(zo, i, j, k) (((zo)->layoutMethod == ZORDER_LAYOUT) ? (zoGetIndexZOrder(zo, i, j, k)) : (zoGetIndexArrayOrder(zo, i, j, k)))
#else
    off_t zoGetIndex(const ZOrderStruct *zo, off_t i, off_t j, off_t k);
    off_t zoGetIndexZOrder(const ZOrderStruct *zo, off_t i, off_t j, off_t k);
    off_t zoGetIndexArrayOrder(const ZOrderStruct *zo, off_t i, off_t j, off_t k);
#endif

#ifdef __cplusplus
}
#endif

#endif
