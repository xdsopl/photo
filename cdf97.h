/*
Cohen–Daubechies–Feauveau 9/7 wavelet in floating point, scaled to the gains
of the integer 5/3 wavelet of the DWT project, whose bit-plane coder expects
those gains: one bit plane less per level. Rounds once at the end.

Lifting coefficients from:
Factoring wavelet transforms into lifting steps
by Ingrid Daubechies and Wim Sweldens - 1996

Copyright 2021, 2026 Ahmet Inan <xdsopl@gmail.com>
*/

#pragma once

#include "libc.h"

static const float cdf97_A = -1.586134342f, cdf97_B = -0.05298011854f,
	cdf97_C = 0.8829110762f, cdf97_D = 0.4435068522f, cdf97_E = 1.149604398f;
// orthonormal 9/7 has gain sqrt(2) in both bands, integer 5/3 has 1 in low and 2 in high
#define CDF97_LO (cdf97_E * 0.70710678f)
#define CDF97_HI (1.41421356f / cdf97_E)

// one level along N samples, lifting in place on in, deinterleaving into out
static void cdf97(float *out, float *in, int N, int SO, int SI, int CH)
{
	float A = cdf97_A, B = cdf97_B, C = cdf97_C, D = cdf97_D;
	int M = N & ~1, K = N + (N & 1);
	for (int i = 1; i < N - 1; i += 2)
		for (int c = 0; c < CH; ++c)
			in[i * SI + c] += A * (in[(i - 1) * SI + c] + in[(i + 1) * SI + c]);
	if (!(N & 1))
		for (int c = 0; c < CH; ++c)
			in[(N - 1) * SI + c] += A * (2.f * in[(N - 2) * SI + c]);
	for (int c = 0; c < CH; ++c)
		in[c] += B * (2.f * in[SI + c]);
	for (int i = 2; i < M; i += 2)
		for (int c = 0; c < CH; ++c)
			in[i * SI + c] += B * (in[(i - 1) * SI + c] + in[(i + 1) * SI + c]);
	if (N & 1)
		for (int c = 0; c < CH; ++c)
			in[(N - 1) * SI + c] += B * (2.f * in[(N - 2) * SI + c]);
	for (int i = 1; i < N - 1; i += 2)
		for (int c = 0; c < CH; ++c)
			in[i * SI + c] += C * (in[(i - 1) * SI + c] + in[(i + 1) * SI + c]);
	if (!(N & 1))
		for (int c = 0; c < CH; ++c)
			in[(N - 1) * SI + c] += C * (2.f * in[(N - 2) * SI + c]);
	for (int c = 0; c < CH; ++c)
		in[c] += D * (2.f * in[SI + c]);
	for (int i = 2; i < M; i += 2)
		for (int c = 0; c < CH; ++c)
			in[i * SI + c] += D * (in[(i - 1) * SI + c] + in[(i + 1) * SI + c]);
	if (N & 1)
		for (int c = 0; c < CH; ++c)
			in[(N - 1) * SI + c] += D * (2.f * in[(N - 2) * SI + c]);
	for (int i = 0; i < M; i += 2) {
		for (int c = 0; c < CH; ++c) {
			out[i / 2 * SO + c] = in[i * SI + c] * CDF97_LO;
			out[(i + K) / 2 * SO + c] = in[(i + 1) * SI + c] * CDF97_HI;
		}
	}
	if (N & 1)
		for (int c = 0; c < CH; ++c)
			out[(N - 1) / 2 * SO + c] = in[(N - 1) * SI + c] * CDF97_LO;
}

static void icdf97(float *out, float *in, int N, int SO, int SI, int CH)
{
	float A = cdf97_A, B = cdf97_B, C = cdf97_C, D = cdf97_D;
	int M = N & ~1, K = N + (N & 1);
	for (int i = 0; i < M; i += 2) {
		for (int c = 0; c < CH; ++c) {
			out[i * SO + c] = in[i / 2 * SI + c] / CDF97_LO;
			out[(i + 1) * SO + c] = in[(i + K) / 2 * SI + c] / CDF97_HI;
		}
	}
	if (N & 1)
		for (int c = 0; c < CH; ++c)
			out[(N - 1) * SO + c] = in[(N - 1) / 2 * SI + c] / CDF97_LO;
	for (int c = 0; c < CH; ++c)
		out[c] -= D * (2.f * out[SO + c]);
	for (int i = 2; i < M; i += 2)
		for (int c = 0; c < CH; ++c)
			out[i * SO + c] -= D * (out[(i - 1) * SO + c] + out[(i + 1) * SO + c]);
	if (N & 1)
		for (int c = 0; c < CH; ++c)
			out[(N - 1) * SO + c] -= D * (2.f * out[(N - 2) * SO + c]);
	for (int i = 1; i < N - 1; i += 2)
		for (int c = 0; c < CH; ++c)
			out[i * SO + c] -= C * (out[(i - 1) * SO + c] + out[(i + 1) * SO + c]);
	if (!(N & 1))
		for (int c = 0; c < CH; ++c)
			out[(N - 1) * SO + c] -= C * (2.f * out[(N - 2) * SO + c]);
	for (int c = 0; c < CH; ++c)
		out[c] -= B * (2.f * out[SO + c]);
	for (int i = 2; i < M; i += 2)
		for (int c = 0; c < CH; ++c)
			out[i * SO + c] -= B * (out[(i - 1) * SO + c] + out[(i + 1) * SO + c]);
	if (N & 1)
		for (int c = 0; c < CH; ++c)
			out[(N - 1) * SO + c] -= B * (2.f * out[(N - 2) * SO + c]);
	for (int i = 1; i < N - 1; i += 2)
		for (int c = 0; c < CH; ++c)
			out[i * SO + c] -= A * (out[(i - 1) * SO + c] + out[(i + 1) * SO + c]);
	if (!(N & 1))
		for (int c = 0; c < CH; ++c)
			out[(N - 1) * SO + c] -= A * (2.f * out[(N - 2) * SO + c]);
}

// the levels recursively, each one leaving its four subbands in place, the lowpass top left for the next level
static void forward97(float *out, float *in, int N0, int W, int H, int SW, int CH)
{
	for (int j = 0; j < H; ++j) {
		cdf97(out + SW * j, in + SW * j, W, CH, CH, CH);
		memcpy(in + SW * j, out + SW * j, sizeof(float) * W * CH);
	}
	cdf97(out, in, H, SW, SW, W * CH);
	int W2 = (W + 1) / 2, H2 = (H + 1) / 2;
	for (int j = 0; j < H2; ++j)
		memcpy(in + SW * j, out + SW * j, sizeof(float) * W2 * CH);
	if (W2 >= N0 && H2 >= N0)
		forward97(out, in, N0, W2, H2, SW, CH);
}

static void inverse97(float *out, float *in, int N0, int W, int H, int SW, int CH)
{
	int W2 = (W + 1) / 2, H2 = (H + 1) / 2;
	if (W2 >= N0 && H2 >= N0)
		inverse97(out, in, N0, W2, H2, SW, CH);
	icdf97(out, in, H, SW, SW, W * CH);
	for (int j = 0; j < H; ++j)
		memcpy(in + SW * j, out + SW * j, sizeof(float) * W * CH);
	for (int j = 0; j < H; ++j) {
		icdf97(out + SW * j, in + SW * j, W, CH, CH, CH);
		memcpy(in + SW * j, out + SW * j, sizeof(float) * W * CH);
	}
}

static int round97(float v)
{
	return v < 0.f ? -(int)(0.5f - v) : (int)(v + 0.5f);
}

// norms of what the inverse makes of a coefficient of one, along a single dimension of L samples over T levels:
// lo[k * L + i] for the lowpass index i and hi[k * L + i] for the highpass index i at level k, the finest at zero.
// Only those within E of the ends of a band differ from its middle, so only those are computed one by one
static int norms97(float *lo, float *hi, int L, int T)
{
	enum { E = 6 };
	float *a = malloc(sizeof(float) * L), *b = malloc(sizeof(float) * L);
	if (!a || !b) {
		free(a);
		free(b);
		return 0;
	}
	int len[17];
	len[0] = L;
	for (int k = 0; k < T; ++k)
		len[k + 1] = (len[k] + 1) / 2;
	for (int k = 0; k < T; ++k) {
		for (int band = 0; band < 2; ++band) {
			int size = band ? len[k] / 2 : len[k + 1];
			float *tab = (band ? hi : lo) + k * L;
			for (int i = 0; i < size; ++i) {
				int edge = i < E || i >= size - E, mid = i == size / 2;
				if (!edge && !mid)
					continue;
				for (int j = 0; j < L; ++j)
					a[j] = 0;
				a[band ? len[k + 1] + i : i] = 1;
				for (int j = k; j >= 0; --j) {
					icdf97(b, a, len[j], 1, 1, 1);
					for (int m = 0; m < len[j]; ++m)
						a[m] = b[m];
				}
				float sum = 0;
				for (int j = 0; j < L; ++j)
					sum += a[j] * a[j];
				tab[i] = __builtin_sqrtf(sum);
			}
			for (int i = E; i < size - E; ++i)
				tab[i] = tab[size / 2];
		}
	}
	free(a);
	free(b);
	return 1;
}

/*
The bit-plane coder takes a coefficient of level l, counted from the coarsest, to be worth 2^-l of one as large
at the coarsest level, the same for all three subbands of a level. The weight w of each coefficient corrects that
to what it is really worth after the inverse: its norm, which is half as much for HH as for HL and LH and differs
near the edges. Coefficients are multiplied by w before rounding and divided by w after decoding.
The lowpass of the coarsest level, the root image, is coded as it is, with a weight of one.
*/
static float *weights97(int W, int H, int N0)
{
	int T = 1;
	for (int w = W, h = H; (w + 1) / 2 >= N0 && (h + 1) / 2 >= N0; w = (w + 1) / 2, h = (h + 1) / 2)
		++T;
	float *xlo = malloc(sizeof(float) * T * W), *xhi = malloc(sizeof(float) * T * W);
	float *ylo = malloc(sizeof(float) * T * H), *yhi = malloc(sizeof(float) * T * H);
	float *weight = malloc(sizeof(float) * W * H);
	if (!xlo || !xhi || !ylo || !yhi || !weight || !norms97(xlo, xhi, W, T) || !norms97(ylo, yhi, H, T)) {
		free(xlo);
		free(xhi);
		free(ylo);
		free(yhi);
		free(weight);
		return 0;
	}
	// for each index along a dimension the level at which it is highpass, T if never, and its index there
	int *xk = malloc(sizeof(int) * (W + H)), *yk = xk + W;
	if (!xk) {
		free(xlo);
		free(xhi);
		free(ylo);
		free(yhi);
		free(weight);
		return 0;
	}
	for (int d = 0; d < 2; ++d) {
		int L = d ? H : W, *lev = d ? yk : xk;
		for (int i = 0; i < L; ++i) {
			int k = 0;
			for (int len = L; k < T && i < (len + 1) / 2; len = (len + 1) / 2)
				++k;
			lev[i] = k;
		}
	}
	// the half way index of each level along both dimensions
	int xh[16], yh[16];
	for (int k = 0, w = W, h = H; k < T; ++k, w = (w + 1) / 2, h = (h + 1) / 2) {
		xh[k] = (w + 1) / 2;
		yh[k] = (h + 1) / 2;
	}
	// so an interior HL coefficient of the finest level keeps a weight of one
	float scale = 1.f / (xhi[W / 4] * ylo[H / 4] * (float)(1 << (T - 1)));
	for (int y = 0; y < H; ++y) {
		for (int x = 0; x < W; ++x) {
			int k = xk[x] < yk[y] ? xk[x] : yk[y];
			if (k == T) {
				weight[W * y + x] = 1;
				continue;
			}
			float nx = xk[x] == k ? xhi[k * W + x - xh[k]] : xlo[k * W + x];
			float ny = yk[y] == k ? yhi[k * H + y - yh[k]] : ylo[k * H + y];
			weight[W * y + x] = nx * ny * (float)(1 << (T - 1 - k)) * scale;
		}
	}
	free(xk);
	free(xlo);
	free(xhi);
	free(ylo);
	free(yhi);
	return weight;
}

// from and to the integers of the bit-plane coder, return zero if out of memory.
// The inverse of only the coarser levels of a picture of FW by FH takes the weights of the whole
int forward_transform(int *out, int *in, int N0, int W, int H, int SW, int CH)
{
	int n = SW * H;
	float *f = malloc(sizeof(float) * n), *g = malloc(sizeof(float) * n);
	float *weight = weights97(W, H, N0);
	if (!f || !g || !weight) {
		free(f);
		free(g);
		free(weight);
		return 0;
	}
	for (int i = 0; i < n; ++i)
		f[i] = in[i];
	forward97(g, f, N0, W, H, SW, CH);
	for (int y = 0; y < H; ++y)
		for (int x = 0; x < W; ++x)
			for (int c = 0; c < CH; ++c)
				out[SW * y + CH * x + c] = round97(g[SW * y + CH * x + c] * weight[W * y + x]);
	free(f);
	free(g);
	free(weight);
	return 1;
}

int inverse_transform(int *out, int *in, int N0, int W, int H, int SW, int CH, int FW, int FH)
{
	int n = SW * H;
	float *f = malloc(sizeof(float) * n), *g = malloc(sizeof(float) * n);
	float *weight = weights97(FW, FH, N0);
	if (!f || !g || !weight) {
		free(f);
		free(g);
		free(weight);
		return 0;
	}
	for (int y = 0; y < H; ++y)
		for (int x = 0; x < W; ++x)
			for (int c = 0; c < CH; ++c)
				f[SW * y + CH * x + c] = in[SW * y + CH * x + c] / weight[FW * y + x];
	inverse97(g, f, N0, W, H, SW, CH);
	for (int i = 0; i < n; ++i)
		out[i] = in[i] = round97(g[i]);
	free(f);
	free(g);
	free(weight);
	return 1;
}
