/*
Check that the WebAssembly module matches the native encoder, and the native decoder to within one

Copyright 2026 Ahmet Inan <xdsopl@gmail.com>

usage: node check.mjs input.pnm encoded.photo decoded.pnm CAPACITY PIXELS
*/

import { readFileSync } from 'node:fs';
import { load } from './photo.js';

function readPnm(name) {
	const buf = readFileSync(name);
	let pos = 0;
	const space = () => buf[pos] == 35 || /\s/.test(String.fromCharCode(buf[pos]));
	const token = () => {
		while (space()) {
			if (buf[pos] == 35)
				while (buf[pos] != 10)
					++pos;
			++pos;
		}
		let str = '';
		while (pos < buf.length && !space())
			str += String.fromCharCode(buf[pos++]);
		return str;
	};
	const magic = token(), width = +token(), height = +token();
	token();
	++pos;
	const channels = magic == 'P5' ? 1 : 3;
	const pixels = buf.subarray(pos, pos + channels * width * height);
	const data = new Uint8ClampedArray(4 * width * height);
	for (let i = 0; i < width * height; ++i) {
		for (let c = 0; c < 3; ++c)
			data[4 * i + c] = pixels[channels * i + (channels == 1 ? 0 : c)];
		data[4 * i + 3] = 255;
	}
	return { width, height, channels, data };
}

function fail(message) {
	console.error(message);
	process.exit(1);
}

const [input, encoded, decoded, capacity, pixels] = process.argv.slice(2);
const photo = await load();

const original = readPnm(input);
const bytes = photo.encode(original, { capacity: +capacity, gray: original.channels == 1 });
if (Buffer.compare(Buffer.from(bytes), readFileSync(encoded)))
	fail(`wasm encoder output differs from ${encoded}`);

const expected = readPnm(decoded);
const image = photo.decode(bytes, { maxPixels: +pixels });
if (image.width != expected.width || image.height != expected.height || image.channels != expected.channels)
	fail(`wasm decoder size differs from ${decoded}`);
// with -ffast-math, the floating point of the inverse wavelet may round a few pixels the other way
for (let i = 0; i < image.data.length; ++i)
	if (Math.abs(image.data[i] - expected.data[i]) > 1)
		fail(`wasm decoder output differs from ${decoded} by more than one`);

// a picture of fewer bytes or pixels is a smaller or blurrier one, but its colors stay those of the original
const mean = (img) => {
	const sum = [0, 0, 0];
	for (let i = 0; i < img.data.length; i += 4)
		for (let c = 0; c < 3; ++c)
			sum[c] += img.data[i + c];
	return sum.map((v) => v / (img.width * img.height));
};
// the very smallest pictures are the 9/7 lowpass of large parts of the original, not their plain average
const want = mean(original), have = mean(image), tolerance = image.width * image.height < 64 ? 12 : 4;
for (let c = 0; c < 3; ++c)
	if (Math.abs(want[c] - have[c]) > tolerance)
		fail(`mean color of the ${image.width}x${image.height} picture is ${have.map((v) => v.toFixed(1))} instead of ${want.map((v) => v.toFixed(1))}`);
