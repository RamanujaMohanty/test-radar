/*
 * Library API for Z-Order Memory Layout (zorder-lib), Copyright (c)
 * 2015, The Regents of the University of California, through Lawrence
 * Berkeley National Laboratory. All rights reserved.
 * E. Wes Bethel, LBNL (Nov 2021 ndim-aware update)
 *
 * CSC 746 note: Fixed logic bug in zoSetLayoutMethod (|| -> &&) and added
 * char* cast for standard-compliant pointer arithmetic in zoConvertArrayOrderToZOrder.
 */

#include "zorder.h"

static int
zoRoundUpPowerOfTwo(off_t n)
{
    float f;
    int r, t;

    f = (float)n;
    f = log2f(f);
    f = ceilf(f);
    t = (int)f;

    r = 1;
    while (t > 0)
    {
        r = r << 1;
        t--;
    }

    return r;
}

static size_t
zoNumBits(size_t t)
{
    size_t n;
    for (n = 0; t > 0; n++)
        t = t >> 1;
    return n;
}

ZOrderStruct *
zoInitZOrderIndexing(size_t iSize,
                     size_t jSize,
                     size_t kSize,
                     ZOLayoutEnum layoutMethod)
{
    ZOrderStruct *zo = NULL;
    size_t i;
    size_t t;
    int n_iBits, n_jBits, n_kBits;

    if ((zo = (ZOrderStruct *)calloc(1, sizeof(ZOrderStruct))) == NULL)
        return NULL;

    zo->layoutMethod = layoutMethod;
    zo->src_iSize = iSize;
    zo->src_jSize = jSize;
    zo->src_kSize = kSize;

    if (iSize > 1) {
        zo->ndim = 1;
        if (jSize > 1) {
            zo->ndim = 2;
            if (kSize > 1) {
                zo->ndim = 3;
            }
        }
    }

    if ((zo->jOffsets = (off_t *)malloc(sizeof(off_t) * jSize)) == NULL)
    {
        free((void *)zo);
        return NULL;
    }

    zo->jOffsets[0] = 0;
    t = iSize;
    for (i = 1; i < jSize; i++, t += iSize)
        zo->jOffsets[i] = (off_t)t;

    if ((zo->kOffsets = (off_t *)malloc(sizeof(off_t) * kSize)) == NULL)
    {
        free((void *)zo->jOffsets);
        free((void *)zo);
        return NULL;
    }

    zo->kOffsets[0] = 0;
    t = iSize * jSize;
    for (i = 1; i < kSize; i++, t += (iSize * jSize))
        zo->kOffsets[i] = (off_t)t;

#if POWER_OF_TWO
    zo->zo_iSize = (size_t)zoRoundUpPowerOfTwo((off_t)iSize);
    zo->zo_jSize = 1;
    zo->zo_kSize = 1;
    if (zo->ndim > 1) {
        zo->zo_jSize = (size_t)zoRoundUpPowerOfTwo((off_t)jSize);
        if (zo->ndim > 2) {
            zo->zo_kSize = (size_t)zoRoundUpPowerOfTwo((off_t)kSize);
        }
    }
#else
    bad-code-path;
#endif

    zo->zIbits = (off_t *)calloc(zo->zo_iSize, sizeof(off_t));
    zo->zJbits = (off_t *)calloc(zo->zo_jSize, sizeof(off_t));
    zo->zKbits = (off_t *)calloc(zo->zo_kSize, sizeof(off_t));

    n_iBits = (int)zoNumBits(zo->zo_iSize);
    n_jBits = (int)zoNumBits(zo->zo_jSize);
    n_kBits = (int)zoNumBits(zo->zo_kSize);

    {
        size_t idx;
        int b;
        off_t s, d, mask;
        int shiftAmount = zo->ndim;

        for (idx = 0; idx < zo->src_kSize; idx++)
        {
            d = 0;
            mask = 0x4;
            s = (off_t)idx;
            for (b = 0; b < n_kBits; b++)
            {
                if (s & 0x1)
                    d |= mask;
                s = s >> 1;
                mask = mask << shiftAmount;
            }
            zo->zKbits[idx] = d;
        }

        for (idx = 0; idx < zo->src_jSize; idx++)
        {
            d = 0;
            mask = 0x2;
            s = (off_t)idx;
            for (b = 0; b < n_jBits; b++)
            {
                if (s & 0x1)
                    d |= mask;
                s = s >> 1;
                mask = mask << shiftAmount;
            }
            zo->zJbits[idx] = d;
        }

        for (idx = 0; idx < zo->src_iSize; idx++)
        {
            d = 0;
            mask = 0x1;
            s = (off_t)idx;
            for (b = 0; b < n_iBits; b++)
            {
                if (s & 0x1)
                    d |= mask;
                s = s >> 1;
                mask = mask << shiftAmount;
            }
            zo->zIbits[idx] = d;
        }
    }

    zo->zo_totalSize = (size_t)(zoGetIndexZOrder(zo, zo->src_iSize - 1, zo->src_jSize - 1, zo->src_kSize - 1) + 1);
    return zo;
}

ZOStatusEnum
zoConvertArrayOrderToZOrder(void *src,
                            void **dst,
                            size_t sizeOfThing,
                            const ZOrderStruct *zo)
{
    char *s, *d;
    size_t i, j, k;
    off_t sIndx, dIndx;
    size_t nelem = zo->zo_totalSize;

    if ((d = (char *)calloc(nelem, sizeOfThing)) == NULL)
        return ZORDER_ERROR;

    s = (char *)src;
    sIndx = 0;

    for (k = 0; k < zo->src_kSize; k++)
    {
        for (j = 0; j < zo->src_jSize; j++)
        {
            for (i = 0; i < zo->src_iSize; i++)
            {
                dIndx = zoGetIndexZOrder(zo, i, j, k);
                memcpy(d + (size_t)dIndx * sizeOfThing, s + (size_t)sIndx * sizeOfThing, sizeOfThing);
                sIndx++;
            }
        }
    }

    *dst = (void *)d;
    return ZORDER_OK;
}

#if !(ZORDER_INDEXING_MACROS)
off_t zoGetIndex(const ZOrderStruct *zo, off_t i, off_t j, off_t k)
{
    if (zo->layoutMethod == ZORDER_LAYOUT)
        return zoGetIndexZOrder(zo, i, j, k);
    else if (zo->layoutMethod == AORDER_LAYOUT)
        return zoGetIndexArrayOrder(zo, i, j, k);
    return -1;
}

off_t zoGetIndexZOrder(const ZOrderStruct *zo, off_t i, off_t j, off_t k)
{
    return zo->zKbits[k] | zo->zJbits[j] | zo->zIbits[i];
}

off_t zoGetIndexArrayOrder(const ZOrderStruct *zo, off_t i, off_t j, off_t k)
{
    return i + zo->jOffsets[j] + zo->kOffsets[k];
}
#endif

ZOStatusEnum
zoSetLayoutMethod(ZOrderStruct *zo,
                  ZOLayoutEnum layoutMethod)
{
    /* Fixed bug: was || which always evaluated to true */
    if (layoutMethod != ZORDER_LAYOUT && layoutMethod != AORDER_LAYOUT)
        return ZORDER_ERROR;

    zo->layoutMethod = layoutMethod;
    return ZORDER_OK;
}

ZOLayoutEnum
zoGetLayoutMethod(const ZOrderStruct *zo)
{
    return zo->layoutMethod;
}
