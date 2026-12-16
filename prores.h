/*
 *  Decoder for Apple ProRes 422 (Proxy, LT, 422, HQ) and 4444 (4444, 4444 XQ),
 *  written from SMPTE RDD 36:2022, "Apple ProRes Bitstream Syntax and Decoding
 *  Process"; the numbers in prores.c are those of its sections.
 *
 *  It is kept free of any GPAC or emscripten dependency, so it can be compiled
 *  and tested natively. The alpha channel of 4444 files is skipped. ProRes RAW
 *  is another codec.
 */

#ifndef _PRORES_H_
#define _PRORES_H_

#include <stddef.h>

typedef struct ProRes ProRes;

typedef struct
{
	unsigned int width, height;
	int chroma_444;      /* 4:4:4, otherwise 4:2:2 */
	int interlaced;      /* 0, 1 when the top field comes first, 2 when the bottom one does */
	int has_alpha;
	unsigned int aspect; /* 0 not given, 1 square pixels, 2 for a 4:3 picture, 3 for 16:9 */
	unsigned int primaries, transfer, matrix; /* as in ITU-T H.273, 0 when not given */
} ProResInfo;

#define PRORES_OK              0
#define PRORES_ERR_MEMORY     -1
#define PRORES_ERR_BITSTREAM  -2   /* damaged: what could be read is in the picture */
#define PRORES_ERR_VARIANT    -3   /* not ProRes, or a version not known here */

/* depth: bits of the samples to give, 8 to 16 */
ProRes *prores_open(unsigned int depth);

/* Reads the header of a frame. Either PRORES_OK or PRORES_ERR_VARIANT. */
int prores_info(const unsigned char *data, size_t size, ProResInfo *info);

/* Decodes a frame. Frames do not depend on one another. */
int prores_decode(ProRes *dec, const unsigned char *data, size_t size);

/* A plane of the picture, 0 to 2 for Y, Cb and Cr; stride is in samples.
 * Valid until the next call to prores_decode. */
const unsigned short *prores_plane(const ProRes *dec, int plane, size_t *stride);

void prores_close(ProRes *dec);

/* The inverse transform alone, for the test of annex A: 64 coefficients, in
 * rows, become samples of -256 to 256. */
void prores_idct(float block[64]);

#endif
