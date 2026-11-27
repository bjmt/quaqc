#ifndef LIBBIGWIG_DEFLATE_H
#define LIBBIGWIG_DEFLATE_H

// quaqc addition: zlib-format (de)compression through libdeflate when quaqc
// links it (BW_LIBDEFLATE), otherwise through zlib as upstream.

#include <zlib.h>

#ifdef BW_LIBDEFLATE
#include "libdeflate.h"

static inline int bw_compress(void *out, uLongf *out_n, const void *in, uLong in_n, int level) {
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(level < 0 ? 6 : level);
    if(!c) return Z_MEM_ERROR;
    size_t n = libdeflate_zlib_compress(c, in, in_n, out, *out_n);
    libdeflate_free_compressor(c);
    if(!n) return Z_BUF_ERROR;
    *out_n = n;
    return Z_OK;
}

static inline int bw_uncompress(void *out, uLongf *out_n, const void *in, uLong in_n) {
    struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
    if(!d) return Z_MEM_ERROR;
    size_t n = 0;
    enum libdeflate_result r = libdeflate_zlib_decompress(d, in, in_n, out, *out_n, &n);
    libdeflate_free_decompressor(d);
    if(r != LIBDEFLATE_SUCCESS) return Z_DATA_ERROR;
    *out_n = n;
    return Z_OK;
}
#else
#define bw_compress(out, out_n, in, in_n, level) compress2(out, out_n, in, in_n, level)
#define bw_uncompress(out, out_n, in, in_n) uncompress(out, out_n, in, in_n)
#endif

#endif
