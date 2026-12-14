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

// from and to the integers of the bit-plane coder, return zero if out of memory
int forward_transform(int *out, int *in, int N0, int W, int H, int SW, int CH)
{
	int n = SW * H;
	float *f = malloc(sizeof(float) * n), *g = malloc(sizeof(float) * n);
	if (!f || !g) {
		free(f);
		free(g);
		return 0;
	}
	for (int i = 0; i < n; ++i)
		f[i] = in[i];
	forward97(g, f, N0, W, H, SW, CH);
	for (int i = 0; i < n; ++i)
		out[i] = round97(g[i]);
	free(f);
	free(g);
	return 1;
}

int inverse_transform(int *out, int *in, int N0, int W, int H, int SW, int CH)
{
	int n = SW * H;
	float *f = malloc(sizeof(float) * n), *g = malloc(sizeof(float) * n);
	if (!f || !g) {
		free(f);
		free(g);
		return 0;
	}
	for (int i = 0; i < n; ++i)
		f[i] = in[i];
	inverse97(g, f, N0, W, H, SW, CH);
	for (int i = 0; i < n; ++i)
		out[i] = in[i] = round97(g[i]);
	free(f);
	free(g);
	return 1;
}
