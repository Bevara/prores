/* See prores.h. */

#include "prores.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;

#define MAX_SLICE_MBS 8
#define MAX_PIXELS (1u << 27)

struct ProRes
{
	unsigned int depth;
	ProResInfo info;
	u16 *plane[3];
	size_t capacity[3], stride[3];
	u8 weights[2][64];  /* luma, chroma; in rows */
	u8 position[64];    /* where the nth coefficient of a block goes */
	float blocks[MAX_SLICE_MBS * 4][64];
};

static unsigned int rd16(const u8 *p)
{
	return p[0] << 8 | p[1];
}

static u32 rd32(const u8 *p)
{
	return (u32)p[0] << 24 | p[1] << 16 | p[2] << 8 | p[3];
}

/* ---- bits ---------------------------------------------------------------- */

typedef struct
{
	const u8 *p, *end;
	uint64_t cache; /* the next bits, from the top; zeros after the end */
	int bits;       /* how many of them are in the cache, negative past the end */
} Bits;

/* At least 56 bits, or all that remain. */
static void refill(Bits *b)
{
	while (b->bits <= 56 && b->p < b->end)
	{
		b->cache |= (uint64_t)*b->p++ << (56 - b->bits);
		b->bits += 8;
	}
}

static u32 get(Bits *b, int n)
{
	u32 v = n ? (u32)(b->cache >> (64 - n)) : 0;
	b->cache <<= n;
	b->bits -= n;
	return v;
}

/* Section 5, endOfData(): fewer than 32 bits, all zero */
static int at_end(const Bits *b)
{
	return b->p == b->end && (b->bits <= 0 || (b->bits < 32 && !b->cache));
}

/* ---- codes, 7.1.1 -------------------------------------------------------- */

/* A Golomb-Rice code for the small values, then an exponential one. The
 * exponential code of order k alone is {0, k, k + 1}. */
typedef struct
{
	u8 last_q, rice, exp;
} Code;

#define EXP(k) {0, k, (k) + 1}

static const Code FIRST_DC_CODE = EXP(5);
static const Code DC_CODES[4] = {EXP(0), EXP(1), {1, 2, 3}, EXP(3)};
static const Code RUN_CODES[16] = {
	{2, 0, 1}, {2, 0, 1}, {1, 0, 1}, {1, 0, 1}, EXP(0), {1, 1, 2}, {1, 1, 2}, {1, 1, 2},
	{1, 1, 2}, EXP(1), EXP(1), EXP(1), EXP(1), EXP(1), EXP(1), EXP(2)};
static const Code LEVEL_CODES[9] = {
	{2, 0, 2}, {1, 0, 1}, {2, 0, 1}, EXP(0), EXP(1), EXP(1), EXP(1), EXP(1), EXP(2)};

#define BAD_SYMBOL 0xFFFFFFFFu
#define MAX_EXP_BITS 20 /* more than the largest coefficient needs */

static u32 get_symbol(Bits *b, const Code *c)
{
	u32 top;
	int q;

	refill(b);
	top = (u32)(b->cache >> 32);
	if (!top)
		return BAD_SYMBOL;
	q = __builtin_clz(top);
	if (q <= c->last_q)
	{
		get(b, q + 1);
		return (u32)q << c->rice | get(b, c->rice);
	}
	else
	{
		int n = q - (c->last_q + 1) + c->exp;
		if (n > MAX_EXP_BITS)
			return BAD_SYMBOL;
		get(b, q); /* at most 23 bits, and 21 more: refill() gave 56 */
		return get(b, n + 1) - (1u << c->exp) + ((u32)(c->last_q + 1) << c->rice);
	}
}

static int to_signed(u32 symbol)
{
	return symbol & 1 ? -(int)(symbol / 2) - 1 : (int)(symbol / 2);
}

/* The coefficients of a component of a slice: those of the same frequency
 * follow one another, block after block (7.2.1). They are put in their place,
 * and multiplied as 7.3 says. nb_blocks is a power of two. */
static int read_coefficients(ProRes *d, const u8 *data, size_t size, unsigned int nb_blocks, const float scale[64], u8 *has_ac)
{
	Bits b = {data, data + size, 0, 0};
	unsigned int n, total = nb_blocks * 64, shift = __builtin_ctz(nb_blocks), run = 4, level = 1;
	int dc, diff = 3;
	u32 s;

	memset(d->blocks, 0, nb_blocks * sizeof(d->blocks[0]));
	memset(has_ac, 0, nb_blocks);

	/* 7.1.1.3 */
	s = get_symbol(&b, &FIRST_DC_CODE);
	if (s == BAD_SYMBOL || b.bits < 0)
		return PRORES_ERR_BITSTREAM;
	dc = to_signed(s);
	d->blocks[0][0] = dc * scale[0];
	for (n = 1; n < nb_blocks; n++)
	{
		int magnitude = abs(diff), sign = diff < 0 ? -1 : 1;
		s = get_symbol(&b, &DC_CODES[magnitude < 3 ? magnitude : 3]);
		if (s == BAD_SYMBOL || b.bits < 0)
			return PRORES_ERR_BITSTREAM;
		diff = sign * to_signed(s);
		dc += diff;
		d->blocks[n][0] = dc * scale[0];
	}

	/* 7.1.1.4 */
	while (refill(&b), !at_end(&b))
	{
		unsigned int at, block;
		s = get_symbol(&b, &RUN_CODES[run < 15 ? run : 15]);
		if (s == BAD_SYMBOL || s >= total - n)
			return PRORES_ERR_BITSTREAM;
		run = s;
		n += run;
		s = get_symbol(&b, &LEVEL_CODES[level < 8 ? level : 8]);
		if (s == BAD_SYMBOL || b.bits < 1)
			return PRORES_ERR_BITSTREAM;
		level = s;
		at = d->position[n >> shift];
		block = n & (nb_blocks - 1);
		d->blocks[block][at] = (get(&b, 1) ? -(float)(level + 1) : (float)(level + 1)) * scale[at];
		has_ac[block] = 1;
		if (++n == total)
			break;
	}
	return PRORES_OK;
}

/* ---- transform, 7.4 ------------------------------------------------------ */

/* One dimension of the transform, on eight columns at a time: the even and the
 * odd coefficients apart, each as the sum of its cosines. */
static void idct_columns(const float *in, float *out)
{
	/* cos(k * pi / 16) / 2, and 1 / sqrt(8) for k = 0 */
	static const float C0 = 0.35355339059327376f, C1 = 0.49039264020161522f, C2 = 0.46193976625564337f,
		C3 = 0.41573480615127262f, C5 = 0.27778511650980111f, C6 = 0.19134171618254489f, C7 = 0.09754516100806413f;
	int x;
	for (x = 0; x < 8; x++)
	{
		float i0 = in[x], i1 = in[8 + x], i2 = in[16 + x], i3 = in[24 + x];
		float i4 = in[32 + x], i5 = in[40 + x], i6 = in[48 + x], i7 = in[56 + x];
		float s = (i0 + i4) * C0, t = (i0 - i4) * C0;
		float u = i2 * C2 + i6 * C6, v = i2 * C6 - i6 * C2;
		float e0 = s + u, e1 = t + v, e2 = t - v, e3 = s - u;
		float o0 = i1 * C1 + i3 * C3 + i5 * C5 + i7 * C7;
		float o1 = i1 * C3 - i3 * C7 - i5 * C1 - i7 * C5;
		float o2 = i1 * C5 - i3 * C1 + i5 * C7 + i7 * C3;
		float o3 = i1 * C7 - i3 * C5 + i5 * C3 - i7 * C1;
		out[x] = e0 + o0;
		out[8 + x] = e1 + o1;
		out[16 + x] = e2 + o2;
		out[24 + x] = e3 + o3;
		out[32 + x] = e3 - o3;
		out[40 + x] = e2 - o2;
		out[48 + x] = e1 - o1;
		out[56 + x] = e0 - o0;
	}
}

static void transpose(const float *in, float *out)
{
	int x, y;
	for (y = 0; y < 8; y++)
		for (x = 0; x < 8; x++)
			out[x * 8 + y] = in[y * 8 + x];
}

void prores_idct(float block[64])
{
	float a[64], b[64];
	idct_columns(block, a);
	transpose(a, b);
	idct_columns(b, a);
	transpose(a, block);
}

/* 7.5.1: from -256..256 to samples of the wanted depth */
static void put_block(const ProRes *d, float block[64], int has_ac, u16 *dst, size_t stride)
{
	const float scale = (float)(1 << d->depth) / 512, bias = (float)(1 << (d->depth - 1)) + 0.5f;
	const float top = (float)((1 << d->depth) - 1);
	int x, y;

	if (!has_ac)
	{
		float v = block[0] / 8 * scale + bias;
		u16 s = (u16)(v < 0 ? 0 : v > top ? top : v);
		for (y = 0; y < 8; y++, dst += stride)
			for (x = 0; x < 8; x++)
				dst[x] = s;
		return;
	}
	prores_idct(block);
	for (y = 0; y < 8; y++, dst += stride)
		for (x = 0; x < 8; x++)
		{
			float v = block[y * 8 + x] * scale + bias;
			v = v < 0 ? 0 : v;
			dst[x] = (u16)(v > top ? top : v);
		}
}

/* ---- frames -------------------------------------------------------------- */

/* Figures 4 and 5 */
static const u8 SCAN[2][64] = {
	{0, 1, 4, 5, 16, 17, 21, 22,
	 2, 3, 6, 7, 18, 20, 23, 28,
	 8, 9, 12, 13, 19, 24, 27, 29,
	 10, 11, 14, 15, 25, 26, 30, 31,
	 32, 33, 37, 38, 45, 46, 53, 54,
	 34, 36, 39, 44, 47, 52, 55, 60,
	 35, 40, 43, 48, 51, 56, 59, 61,
	 41, 42, 49, 50, 57, 58, 62, 63},
	{0, 2, 8, 10, 32, 34, 35, 41,
	 1, 3, 9, 11, 33, 36, 40, 42,
	 4, 6, 12, 14, 37, 39, 43, 49,
	 5, 7, 13, 15, 38, 44, 48, 50,
	 16, 18, 19, 25, 45, 47, 51, 57,
	 17, 20, 24, 26, 46, 52, 56, 58,
	 21, 23, 27, 30, 53, 55, 59, 62,
	 22, 28, 29, 31, 54, 60, 61, 63}};

/* 5.3: a slice of "mbs" macroblocks. line is the distance, in samples, from a
 * row of the picture to the next: two rows of the frame for a field. */
static int read_slice(ProRes *d, const u8 *p, size_t size, unsigned int mbs, u16 *const dst[3], const size_t line[3])
{
	unsigned int c, i, header, quant, left, chroma_blocks = d->info.chroma_444 ? 4 : 2;
	unsigned int sizes[3];
	int res = PRORES_OK;

	if (size < 6)
		return PRORES_ERR_BITSTREAM;
	header = p[0] >> 3;
	quant = p[1] < 1 ? 1 : p[1] > 224 ? 224 : p[1];
	if (quant > 128)
		quant = 128 + 4 * (quant - 128);
	sizes[0] = rd16(p + 2);
	sizes[1] = rd16(p + 4);
	if (header < 6 || header > size || sizes[0] + sizes[1] > size - header)
		return PRORES_ERR_BITSTREAM;
	left = size - header - sizes[0] - sizes[1];
	sizes[2] = left;
	if (d->info.has_alpha)
	{
		if (header < 8 || rd16(p + 6) > left)
			return PRORES_ERR_BITSTREAM;
		sizes[2] = rd16(p + 6);
	}
	p += header;

	for (c = 0; c < 3; c++)
	{
		unsigned int nb = c ? chroma_blocks : 4, width = nb == 2 ? 8 : 16;
		float scale[64];
		u8 has_ac[MAX_SLICE_MBS * 4];

		for (i = 0; i < 64; i++)
			scale[i] = d->weights[c > 0][i] * quant / 8.0f;
		if (read_coefficients(d, p, sizes[c], nb * mbs, scale, has_ac))
			res = PRORES_ERR_BITSTREAM; /* the rest of the coefficients stay at zero */
		p += sizes[c];

		for (i = 0; i < nb * mbs; i++)
		{
			unsigned int in_mb = i % nb, col, row;
			if (!c)
				col = in_mb & 1, row = in_mb >> 1;      /* figure 6 */
			else
				col = in_mb >> 1, row = in_mb & 1;      /* figures 7 and 8 */
			put_block(d, d->blocks[i], has_ac[i], dst[c] + i / nb * width + col * 8 + row * 8 * line[c], line[c]);
		}
	}
	return res;
}

/* 5.2: a frame, or one of its fields, whose first row is "field" */
static int read_picture(ProRes *d, const u8 *p, size_t size, int field, size_t *used)
{
	unsigned int x, y, c, header, step = d->info.interlaced ? 2 : 1;
	unsigned int mb_width = (d->info.width + 15) / 16;
	unsigned int height = (d->info.height + step - 1 - field) / step, mb_height = (height + 15) / 16;
	unsigned int slice_mbs, per_row = 0, left;
	size_t total, table, line[3];
	const u8 *end;
	int res = PRORES_OK;

	if (size < 8)
		return PRORES_ERR_BITSTREAM;
	header = p[0] >> 3;
	total = rd32(p + 1);
	if (header < 8 || total < header)
		return PRORES_ERR_BITSTREAM;
	if (total > size)
	{
		total = size;
		res = PRORES_ERR_BITSTREAM;
	}
	*used = total;
	end = p + total;
	slice_mbs = 1 << (p[7] >> 4 & 3);

	/* 6.2: as many slices of that size as fit, then smaller ones */
	per_row = mb_width / slice_mbs;
	for (left = mb_width % slice_mbs; left; left &= left - 1)
		per_row++;
	table = (size_t)per_row * mb_height * 2;
	if (header > total || total - header < table)
		return PRORES_ERR_BITSTREAM;

	for (c = 0; c < 3; c++)
		line[c] = d->stride[c] * step;
	p += header;
	{
		const u8 *entry = p;
		p += table;
		for (y = 0; y < mb_height; y++)
		{
			unsigned int mbs = slice_mbs;
			for (x = 0; x < mb_width; x += mbs, entry += 2)
			{
				size_t n = rd16(entry);
				u16 *dst[3];
				while (mbs > mb_width - x)
					mbs /= 2;
				if (n > (size_t)(end - p))
					return PRORES_ERR_BITSTREAM;
				for (c = 0; c < 3; c++)
					dst[c] = d->plane[c] + field * d->stride[c] + y * 16 * line[c]
						+ (size_t)x * (c && !d->info.chroma_444 ? 8 : 16);
				if (read_slice(d, p, n, mbs, dst, line))
					res = PRORES_ERR_BITSTREAM;
				p += n;
			}
		}
	}
	return res;
}

int prores_info(const u8 *p, size_t size, ProResInfo *info)
{
	if (size < 28 || memcmp(p + 4, "icpf", 4) || rd16(p + 8) < 20 || rd16(p + 8) > size - 8)
		return PRORES_ERR_VARIANT;
	p += 8;
	info->width = rd16(p + 8);
	info->height = rd16(p + 10);
	info->chroma_444 = p[12] >> 6 == 3;
	info->interlaced = p[12] >> 2 & 3;
	info->aspect = p[13] >> 4;
	info->primaries = p[14];
	info->transfer = p[15];
	info->matrix = p[16];
	info->has_alpha = (p[17] & 15) != 0;
	if (p[3] > 1 || p[12] >> 6 < 2 || info->interlaced == 3 || !info->width || !info->height
		|| (size_t)info->width * info->height > MAX_PIXELS)
		return PRORES_ERR_VARIANT;
	return PRORES_OK;
}

ProRes *prores_open(unsigned int depth)
{
	ProRes *d = depth < 8 || depth > 16 ? NULL : calloc(1, sizeof(*d));
	if (d)
		d->depth = depth;
	return d;
}

int prores_decode(ProRes *d, const u8 *data, size_t size)
{
	ProResInfo info;
	const u8 *p, *end;
	unsigned int i, c, flags, step;
	size_t rows, used = 0;
	int res = prores_info(data, size, &info);

	if (res)
		return res;
	p = data + 8;
	end = p + rd16(p);
	flags = p[19];

	/* whole macroblocks, what is in excess is simply not shown */
	step = info.interlaced ? 2 : 1;
	rows = (size_t)((info.height + step - 1) / step + 15) / 16 * 16 * step;
	for (c = 0; c < 3; c++)
	{
		size_t stride = (size_t)(info.width + 15) / 16 * (c && !info.chroma_444 ? 8 : 16), n = stride * rows;
		if (n != d->capacity[c])
		{
			free(d->plane[c]);
			d->plane[c] = malloc(n * sizeof(u16));
			d->capacity[c] = d->plane[c] ? n : 0;
			if (!d->plane[c])
				return PRORES_ERR_MEMORY;
			/* a damaged frame shows grey where nothing was ever read */
			for (used = 0; used < n; used++)
				d->plane[c][used] = 1 << (d->depth - 1);
		}
		d->stride[c] = stride;
	}
	d->info = info;

	/* 6.1.1: without a matrix, the weights are 4; the chroma's are the luma's */
	p += 20;
	for (c = 0; c < 2; c++)
	{
		if (flags & (c ? 1 : 2))
		{
			if (end - p < 64)
				return PRORES_ERR_BITSTREAM;
			memcpy(d->weights[c], p, 64);
			p += 64;
		}
		else if (c)
			memcpy(d->weights[1], d->weights[0], 64);
		else
			memset(d->weights[0], 4, 64);
	}
	for (i = 0; i < 64; i++)
		d->position[SCAN[info.interlaced != 0][i]] = i;

	p = end;
	end = data + size;
	if (rd32(data) >= 28 && rd32(data) < size)
		end = data + rd32(data);
	if (end < p)
		return PRORES_ERR_BITSTREAM;
	used = 0;
	res = read_picture(d, p, end - p, info.interlaced == 2, &used);
	if (info.interlaced)
	{
		int second;
		if (!used)
			return PRORES_ERR_BITSTREAM;
		p += used;
		second = read_picture(d, p, end - p, info.interlaced == 1, &used);
		res = res ? res : second;
	}
	return res;
}

const unsigned short *prores_plane(const ProRes *d, int plane, size_t *stride)
{
	*stride = d->stride[plane];
	return d->plane[plane];
}

void prores_close(ProRes *d)
{
	if (!d)
		return;
	free(d->plane[0]);
	free(d->plane[1]);
	free(d->plane[2]);
	free(d);
}
