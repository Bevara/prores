/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / Apple ProRes decoder filter.
 *
 *  ProRes 422 and 4444 pictures come from QuickTime files (isobmff). The
 *  decoder is in prores.c; this file connects it to the pids, and reduces its
 *  4:2:2 or 4:4:4 samples of more than 8 bits to the 8-bit 4:2:0 that the video
 *  encoders take: the samples stay Y'CbCr from end to end, with their matrix.
 *  The alpha channel of 4444 files has no path to them and is dropped.
 */

#include <emscripten/emscripten.h>
#include <gpac/filters.h>
#include <gpac/constants.h>
#include <string.h>

#include "prores.h"

/* Of the decoded samples: enough for the averages to be rounded once only. */
#define DEPTH 14
#define SHIFT (DEPTH - 8)

typedef struct
{
	GF_FilterPid *ipid, *opid;
	ProRes *dec;
	ProResInfo info;
	u32 width, height; /* of the output: even */
	u32 nb_bad;
} GF_ProResCtx;

static void proresdec_set_size(GF_ProResCtx *ctx, u32 width, u32 height)
{
	/* A picture has whole macroblocks under it: the column or the row that
	 * makes an odd dimension even exists. */
	ctx->width = (width + 1) & ~1;
	ctx->height = (height + 1) & ~1;
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_WIDTH, &PROP_UINT(ctx->width));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_HEIGHT, &PROP_UINT(ctx->height));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STRIDE, &PROP_UINT(ctx->width));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STRIDE_UV, &PROP_UINT(ctx->width / 2));
}

static GF_Err proresdec_configure_pid(GF_Filter *filter, GF_FilterPid *pid, Bool is_remove)
{
	GF_ProResCtx *ctx = gf_filter_get_udta(filter);
	const GF_PropertyValue *w, *h;

	if (is_remove)
	{
		if (ctx->opid)
			gf_filter_pid_remove(ctx->opid);
		ctx->opid = ctx->ipid = NULL;
		return GF_OK;
	}
	if (!gf_filter_pid_check_caps(pid))
		return GF_NOT_SUPPORTED;

	ctx->ipid = pid;
	if (!ctx->opid)
		ctx->opid = gf_filter_pid_new(filter);
	if (!ctx->dec)
		ctx->dec = prores_open(DEPTH);
	if (!ctx->opid || !ctx->dec)
		return GF_OUT_OF_MEM;
	memset(&ctx->info, 0, sizeof(ctx->info));

	gf_filter_pid_copy_properties(ctx->opid, pid);
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_VISUAL));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_CODECID, &PROP_UINT(GF_CODECID_RAW));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_PIXFMT, &PROP_UINT(GF_PIXEL_YUV));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_DECODER_CONFIG, NULL);
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_BIT_DEPTH_Y, NULL);
	w = gf_filter_pid_get_property(pid, GF_PROP_PID_WIDTH);
	h = gf_filter_pid_get_property(pid, GF_PROP_PID_HEIGHT);
	if (w && h)
		proresdec_set_size(ctx, w->value.uint, h->value.uint);
	return GF_OK;
}

/* What the frames say, when it changes: it is nearly always on the first. */
static void proresdec_new_info(GF_ProResCtx *ctx, const ProResInfo *info)
{
	if (info->width != ctx->info.width || info->height != ctx->info.height)
	{
		proresdec_set_size(ctx, info->width, info->height);
		/* the container comes first for the shape of the pixels */
		if ((info->aspect == 2 || info->aspect == 3) && !gf_filter_pid_get_property(ctx->ipid, GF_PROP_PID_SAR))
		{
			u32 num = info->height * (info->aspect == 2 ? 4 : 16), den = info->width * (info->aspect == 2 ? 3 : 9);
			gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_SAR, &PROP_FRAC_INT(num, den));
		}
	}
	/* Same numbering as the properties' */
	if ((info->matrix && info->matrix != 2)
		&& (info->matrix != ctx->info.matrix || info->primaries != ctx->info.primaries || info->transfer != ctx->info.transfer))
	{
		gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_COLR_PRIMARIES, &PROP_UINT(info->primaries ? info->primaries : 2));
		gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_COLR_TRANSFER, &PROP_UINT(info->transfer ? info->transfer : 2));
		gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_COLR_MX, &PROP_UINT(info->matrix));
		gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_COLR_RANGE, &PROP_BOOL(GF_FALSE));
	}
	if (info->has_alpha && !ctx->info.has_alpha)
		GF_LOG(GF_LOG_INFO, GF_LOG_CODEC, ("[ProResDec] The alpha channel is dropped\n"));
	ctx->info = *info;
}

static GFINLINE u8 to_8_bits(u32 sum, u32 shift)
{
	u32 v = (sum + (1 << (shift - 1))) >> shift;
	return v > 255 ? 255 : (u8)v;
}

static void proresdec_output(const GF_ProResCtx *ctx, u8 *out)
{
	size_t stride;
	const u16 *plane = prores_plane(ctx->dec, 0, &stride);
	u32 x, y, w = ctx->width / 2, h = ctx->height / 2, c;

	for (y = 0; y < ctx->height; y++, plane += stride)
		for (x = 0; x < ctx->width; x++)
			*out++ = to_8_bits(plane[x], SHIFT);

	for (c = 1; c < 3; c++)
	{
		plane = prores_plane(ctx->dec, c, &stride);
		for (y = 0; y < h; y++)
		{
			/* A row of colour for two of the picture. In an interlaced one, they
			 * are of the same field: rows 0 and 2, 1 and 3, 4 and 6... */
			u32 first = ctx->info.interlaced ? (y & ~1) * 2 + (y & 1) : y * 2;
			const u16 *a = plane + first * stride, *b = a + (ctx->info.interlaced ? 2 : 1) * stride;

			if (!ctx->info.chroma_444)
			{
				for (x = 0; x < w; x++)
					*out++ = to_8_bits(a[x] + b[x], SHIFT + 1);
				continue;
			}
			/* 4:2:0 colour is level with the even columns */
			for (x = 0; x < w; x++)
			{
				u32 at = x * 2, before = at ? at - 1 : 0;
				*out++ = to_8_bits(a[before] + 2 * a[at] + a[at + 1] + b[before] + 2 * b[at] + b[at + 1], SHIFT + 3);
			}
		}
	}
}

static GF_Err proresdec_process(GF_Filter *filter)
{
	GF_ProResCtx *ctx = gf_filter_get_udta(filter);
	GF_FilterPacket *pck, *dst;
	ProResInfo info;
	const u8 *data;
	u32 size;
	u8 *out;
	int err;

	if (!ctx->ipid)
		return GF_OK;
	pck = gf_filter_pid_get_packet(ctx->ipid);
	if (!pck)
	{
		if (gf_filter_pid_is_eos(ctx->ipid))
		{
			if (ctx->nb_bad)
				GF_LOG(GF_LOG_WARNING, GF_LOG_CODEC, ("[ProResDec] %u damaged frames\n", ctx->nb_bad));
			ctx->nb_bad = 0;
			gf_filter_pid_set_eos(ctx->opid);
			return GF_EOS;
		}
		return GF_OK;
	}

	data = gf_filter_pck_get_data(pck, &size);
	err = data ? prores_info(data, size, &info) : PRORES_ERR_VARIANT;
	if (!err)
		err = prores_decode(ctx->dec, data, size);
	if (err == PRORES_ERR_MEMORY || err == PRORES_ERR_VARIANT)
	{
		/* nothing to show for this one */
		if (!ctx->nb_bad)
			GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[ProResDec] %s\n", err == PRORES_ERR_MEMORY ? "Out of memory" : "Not a ProRes 422 or 4444 frame"));
		ctx->nb_bad++;
		gf_filter_pid_drop_packet(ctx->ipid);
		return err == PRORES_ERR_MEMORY ? GF_OUT_OF_MEM : GF_OK;
	}
	if (err)
		ctx->nb_bad++; /* what could be read is in the picture */
	proresdec_new_info(ctx, &info);

	dst = gf_filter_pck_new_alloc(ctx->opid, ctx->width * ctx->height * 3 / 2, &out);
	if (!dst)
	{
		gf_filter_pid_drop_packet(ctx->ipid);
		return GF_OUT_OF_MEM;
	}
	proresdec_output(ctx, out);
	gf_filter_pck_merge_properties(pck, dst);
	gf_filter_pck_set_sap(dst, GF_FILTER_SAP_1);
	gf_filter_pck_set_dependency_flags(dst, 0);
	gf_filter_pck_send(dst);
	gf_filter_pid_drop_packet(ctx->ipid);
	return GF_OK;
}

static void proresdec_finalize(GF_Filter *filter)
{
	GF_ProResCtx *ctx = gf_filter_get_udta(filter);
	prores_close(ctx->dec);
	ctx->dec = NULL;
}

static const GF_FilterCapability ProResDecCaps[] = {
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_VISUAL),
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_CODECID, GF_CODECID_APCO),
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_CODECID, GF_CODECID_APCS),
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_CODECID, GF_CODECID_APCN),
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_CODECID, GF_CODECID_APCH),
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_CODECID, GF_CODECID_AP4H),
	CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_CODECID, GF_CODECID_AP4X),
	CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_VISUAL),
	CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_CODECID, GF_CODECID_RAW),
};

GF_FilterRegister ProResDecRegister = {
	.name = "proresdec",
	GF_FS_SET_DESCRIPTION("Apple ProRes decoder")
	GF_FS_SET_HELP("This filter decodes Apple ProRes 422 (Proxy, LT, 422, HQ) and 4444 (4444, 4444 XQ) to YUV 4:2:0, 8 bits. The alpha channel is dropped; ProRes RAW is not supported.")
	.private_size = sizeof(GF_ProResCtx),
	SETCAPS(ProResDecCaps),
	.configure_pid = proresdec_configure_pid,
	.process = proresdec_process,
	.finalize = proresdec_finalize,
};

const GF_FilterRegister *EMSCRIPTEN_KEEPALIVE proresdec_register(GF_FilterSession *session)
{
	return &ProResDecRegister;
}

#include "filter_register.h"
__attribute__((constructor))
void register_proresdec(void) {
	gf_filter_auto_register("proresdec", proresdec_register);
}
