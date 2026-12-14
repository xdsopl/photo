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

/*
One level along N samples of in to the lowpass half and then the highpass half of out,
with symmetric extension at both ends. The four lifting steps are fused into a single pass:
at sample pair k the first two steps make d1[k] and s1[k] and the last two d2[k - 1] and s2[k - 1],
all in their place in out, so every input is read only once and out is touched while it is still in cache.
The results are the same as from applying the steps one after another.
*/
static inline void cdf97(float *out, const float *in, int N, int SO, int SI, int CH)
{
	const float A = cdf97_A, B = cdf97_B, C = cdf97_C, D = cdf97_D, LO = CDF97_LO, HI = CDF97_HI;
	int H = (N + 1) / 2, M = N / 2;
	float *lo = out, *hi = out + H * SO;
	for (int k = 0; k <= H; ++k) {
		// predict odd sample k from its even neighbors
		if (k < M) {
			const float *xe = in + 2 * k * SI, *xo = xe + SI, *xn = k + 1 < H ? xo + SI : xe;
			float *d = hi + k * SO;
			for (int c = 0; c < CH; ++c)
				d[c] = xo[c] + A * (xe[c] + xn[c]);
		}
		// update even sample k from the details around it
		if (k < H) {
			const float *xe = in + 2 * k * SI;
			float *s = lo + k * SO, *dp = hi + (k ? k - 1 : 0) * SO, *dn = hi + (k < M ? k : k - 1) * SO;
			for (int c = 0; c < CH; ++c)
				s[c] = xe[c] + B * (dp[c] + dn[c]);
		}
		int j = k - 1;
		if (j < 0)
			continue;
		// predict again: d2[j] from s1[j] and s1[j + 1]
		if (j < M) {
			float *d = hi + j * SO, *s = lo + j * SO, *sn = j + 1 < H ? s + SO : s;
			for (int c = 0; c < CH; ++c)
				d[c] += C * (s[c] + sn[c]);
		}
		// update again: s2[j] from d2[j - 1] and d2[j], then scale it, d2[j - 1] is not needed anymore
		float *s = lo + j * SO, *dp = hi + (j ? j - 1 : 0) * SO, *dn = hi + (j < M ? j : j - 1) * SO;
		for (int c = 0; c < CH; ++c)
			s[c] = LO * (s[c] + D * (dp[c] + dn[c]));
		if (j) {
			float *d = hi + (j - 1) * SO;
			for (int c = 0; c < CH; ++c)
				d[c] *= HI;
		}
	}
	if (M == H) {
		float *d = hi + (M - 1) * SO;
		for (int c = 0; c < CH; ++c)
			d[c] *= HI;
	}
}

/*
The inverse of cdf97, also in a single pass: at pair k it undoes the second update to s1[k],
the second prediction to d1[k - 1], the first update to x[2 * (k - 1)] and the first prediction to x[2 * (k - 2) + 1].
*/
static inline void icdf97(float *out, const float *in, int N, int SO, int SI, int CH)
{
	const float A = cdf97_A, B = cdf97_B, C = cdf97_C, D = cdf97_D, LO = 1 / CDF97_LO, HI = 1 / CDF97_HI;
	int H = (N + 1) / 2, M = N / 2;
	const float *lo = in, *hi = in + H * SI;
	for (int k = 0; k <= H + 1; ++k) {
		if (k < H) {
			const float *s = lo + k * SI, *dp = hi + (k ? k - 1 : 0) * SI, *dn = hi + (k < M ? k : k - 1) * SI;
			float *x = out + 2 * k * SO;
			for (int c = 0; c < CH; ++c)
				x[c] = LO * s[c] - D * HI * (dp[c] + dn[c]);
		}
		int j = k - 1;
		if (j >= 0 && j < M) {
			const float *d = hi + j * SI;
			float *x = out + (2 * j + 1) * SO, *s = x - SO, *sn = j + 1 < H ? x + SO : s;
			for (int c = 0; c < CH; ++c)
				x[c] = HI * d[c] - C * (s[c] + sn[c]);
		}
		if (j >= 0 && j < H) {
			float *x = out + 2 * j * SO, *dp = out + (j ? 2 * j - 1 : 1) * SO, *dn = out + (j < M ? 2 * j + 1 : 2 * j - 1) * SO;
			for (int c = 0; c < CH; ++c)
				x[c] -= B * (dp[c] + dn[c]);
		}
		j = k - 2;
		if (j >= 0 && j < M) {
			float *x = out + (2 * j + 1) * SO, *xe = x - SO, *xn = j + 1 < H ? x + SO : xe;
			for (int c = 0; c < CH; ++c)
				x[c] -= A * (xe[c] + xn[c]);
		}
	}
}

/*
The levels recursively, each one leaving its four subbands in place, the lowpass top left for the next level.
The rows go from a to b and the columns back from b to a, so a holds the result and no copies are needed.
A constant number of channels lets the compiler unroll the loops along the rows.
*/
static void forward97(float *a, float *b, int N0, int W, int H, int SW, int CH)
{
	for (int j = 0; j < H; ++j) {
		if (CH == 1)
			cdf97(b + SW * j, a + SW * j, W, 1, 1, 1);
		else
			cdf97(b + SW * j, a + SW * j, W, 3, 3, 3);
	}
	cdf97(a, b, H, SW, SW, W * CH);
	int W2 = (W + 1) / 2, H2 = (H + 1) / 2;
	if (W2 >= N0 && H2 >= N0)
		forward97(a, b, N0, W2, H2, SW, CH);
}

static void inverse97(float *a, float *b, int N0, int W, int H, int SW, int CH)
{
	int W2 = (W + 1) / 2, H2 = (H + 1) / 2;
	if (W2 >= N0 && H2 >= N0)
		inverse97(a, b, N0, W2, H2, SW, CH);
	icdf97(b, a, H, SW, SW, W * CH);
	for (int j = 0; j < H; ++j) {
		if (CH == 1)
			icdf97(a + SW * j, b + SW * j, W, 1, 1, 1);
		else
			icdf97(a + SW * j, b + SW * j, W, 3, 3, 3);
	}
}

// to the nearest integer, halfway away from zero, without a branch
static inline int round97(float v)
{
	return (int)(v + __builtin_copysignf(0.5f, v));
}

/*
Norms of what the inverse makes of a coefficient of one, along a single dimension of L samples over T levels:
norm[k * L + i] for index i of level k, the finest at zero, the lowpass first and then the highpass.
Only those within E of the ends of a band differ from its middle, so only those are computed one by one.
The norm of a coefficient in two dimensions is the product of those along both.
*/
static int norms97(float *norm, int L, int T)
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
			int first = band ? len[k + 1] : 0, size = band ? len[k] / 2 : len[k + 1];
			float *tab = norm + k * L + first;
			for (int i = 0; i < size; ++i) {
				int edge = i < E || i >= size - E, mid = i == size / 2;
				if (!edge && !mid)
					continue;
				for (int j = 0; j < L; ++j)
					a[j] = 0;
				a[first + i] = 1;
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
at the coarsest level, the same for all three subbands of a level. The weight of each coefficient corrects that
to what it is really worth after the inverse: its norm, which is half as much for HH as for HL and LH and differs
near the edges. Coefficients are multiplied by their weight before rounding and divided by it after decoding.
The lowpass of the coarsest level, the root image, is coded as it is, with a weight of one.
Weights of a picture of W by H in norms of T levels with a scale for each, return zero if out of memory.
*/
struct weights97 {
	int T, W, H;
	float *x, *y, scale[16];
};

static void delete_weights97(struct weights97 *w)
{
	free(w->x);
	free(w->y);
}

static int weights97(struct weights97 *w, int W, int H, int N0)
{
	int T = 1;
	for (int a = W, b = H; (a + 1) / 2 >= N0 && (b + 1) / 2 >= N0; a = (a + 1) / 2, b = (b + 1) / 2)
		++T;
	w->T = T;
	w->W = W;
	w->H = H;
	w->x = malloc(sizeof(float) * T * W);
	w->y = malloc(sizeof(float) * T * H);
	if (!w->x || !w->y || !norms97(w->x, W, T) || !norms97(w->y, H, T)) {
		delete_weights97(w);
		return 0;
	}
	// so an interior HL coefficient of the finest level keeps a weight of one
	float unit = 1.f / (w->x[(W + 1) / 2 + W / 4] * w->y[H / 4] * (float)(1 << (T - 1)));
	for (int k = 0; k < T; ++k)
		w->scale[k] = (float)(1 << (T - 1 - k)) * unit;
	return 1;
}

/*
Between the floating point coefficients and the integers of the bit-plane coder, for the coarser levels from level K on,
which cover the top left of the picture with row stride SW and CH channels: the root image as it is and the others
by their weights, rectangle by rectangle. In each of the three subbands of a level, the weight is the product
of a factor for the row and one for the column. Forward multiplies and rounds, backward converts and divides.
*/
static void quantize97(int *q, const float *f, const struct weights97 *w, int SW, int CH)
{
	int lw[17], lh[17];
	lw[0] = w->W;
	lh[0] = w->H;
	for (int k = 0; k < w->T; ++k) {
		lw[k + 1] = (lw[k] + 1) / 2;
		lh[k + 1] = (lh[k] + 1) / 2;
	}
	for (int y = 0; y < lh[w->T]; ++y)
		for (int i = SW * y; i < SW * y + CH * lw[w->T]; ++i)
			q[i] = round97(f[i]);
	for (int k = 0; k < w->T; ++k) {
		const float *fx = w->x + k * w->W, *fy = w->y + k * w->H;
		for (int y = 0; y < lh[k]; ++y) {
			// the lowpass rows only have highpass columns at this level
			int x0 = y < lh[k + 1] ? lw[k + 1] : 0;
			float s = fy[y] * w->scale[k];
			for (int x = x0; x < lw[k]; ++x) {
				float g = s * fx[x];
				for (int c = 0; c < CH; ++c)
					q[SW * y + CH * x + c] = round97(f[SW * y + CH * x + c] * g);
			}
		}
	}
}

static void dequantize97(float *f, const int *q, const struct weights97 *w, int K, int SW, int CH)
{
	int lw[17], lh[17];
	lw[0] = w->W;
	lh[0] = w->H;
	for (int k = 0; k < w->T; ++k) {
		lw[k + 1] = (lw[k] + 1) / 2;
		lh[k + 1] = (lh[k] + 1) / 2;
	}
	for (int y = 0; y < lh[w->T]; ++y)
		for (int i = SW * y; i < SW * y + CH * lw[w->T]; ++i)
			f[i] = q[i];
	for (int k = K; k < w->T; ++k) {
		const float *fx = w->x + k * w->W, *fy = w->y + k * w->H;
		for (int y = 0; y < lh[k]; ++y) {
			int x0 = y < lh[k + 1] ? lw[k + 1] : 0;
			float s = 1 / (fy[y] * w->scale[k]);
			for (int x = x0; x < lw[k]; ++x) {
				float g = s / fx[x];
				for (int c = 0; c < CH; ++c)
					f[SW * y + CH * x + c] = q[SW * y + CH * x + c] * g;
			}
		}
	}
}

// from and to the integers of the bit-plane coder, return zero if out of memory.
// The inverse of only the coarser levels of a picture of FW by FH takes the weights of the whole
int forward_transform(int *out, int *in, int N0, int W, int H, int SW, int CH)
{
	int n = SW * H;
	float *a = malloc(sizeof(float) * n), *b = malloc(sizeof(float) * n);
	struct weights97 w;
	if (!a || !b || !weights97(&w, W, H, N0)) {
		free(a);
		free(b);
		return 0;
	}
	for (int i = 0; i < n; ++i)
		a[i] = in[i];
	forward97(a, b, N0, W, H, SW, CH);
	quantize97(out, a, &w, SW, CH);
	free(a);
	free(b);
	delete_weights97(&w);
	return 1;
}

int inverse_transform(int *out, int *in, int N0, int W, int H, int SW, int CH, int FW, int FH)
{
	int n = SW * H;
	float *a = malloc(sizeof(float) * n), *b = malloc(sizeof(float) * n);
	struct weights97 w;
	if (!a || !b || !weights97(&w, FW, FH, N0)) {
		free(a);
		free(b);
		return 0;
	}
	// the level whose width is that of the coarser levels decoded here
	int K = 0;
	for (int x = FW; x > W; x = (x + 1) / 2)
		++K;
	dequantize97(a, in, &w, K, SW, CH);
	inverse97(a, b, N0, W, H, SW, CH);
	for (int i = 0; i < n; ++i)
		out[i] = in[i] = round97(a[i]);
	free(a);
	free(b);
	delete_weights97(&w);
	return 1;
}
