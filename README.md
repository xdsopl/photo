### Lossy photo compression: wavelet bit planes, cut to any size

Encodes a photo once into a bitstream that can be cut anywhere: one encoded with a capacity of 65536 bytes holds every smaller capacity, byte for byte as the encoder writes it.
No search over quality settings is needed to fit a photo into a given number of bytes, the encoder stops when the capacity is full.

It is the bit-plane coder of [DWT](https://github.com/xdsopl/dwt) with the Cohen–Daubechies–Feauveau 9/7 wavelet in floating point instead of the reversible integer 5/3 wavelet:
it is no longer lossless, but better at the sizes photos are cut to.

Try the live demo in your browser: [xdsopl.github.io/photo](https://xdsopl.github.io/photo/)

Quick start:

Build and run the self test:

```
make check
```

Decode the [rick.photo](rick.photo) file, encoded with a capacity of 65536 bytes, into the [PNM](https://en.wikipedia.org/wiki/Netpbm) picture file ```rick.pnm```:

```
./decode rick.photo rick.pnm
```

View the ```rick.pnm``` picture file in [feh](https://feh.finalrewind.org/):

```
feh rick.pnm
```

Encode the ```rick.pnm``` picture file with a capacity of ```5380``` bytes into ```small.photo```:

```
./encode rick.pnm small.photo 5380
```

Without a capacity, the encoder writes all bit planes, which is close to but not the same as the original picture.

Image width and height must be between ```8``` and ```16384``` pixels, with at most ```33554432``` (2^25) pixels in total, for example ```8192``` x ```4096```.
The capacity must at least hold the header and the root image, the smallest scale of the image, which the decoder needs complete.

### WebAssembly

Build ```photo.wasm``` with clang, no C library or Emscripten needed:

```
make wasm
```

Use it from the browser or from Node through the [photo.js](photo.js) wrapper, with RGBA pixels as in ```ImageData```:

```
import { load } from './photo.js';
const photo = await load();
const bytes = photo.encode(imageData, { capacity: 65536 });
const image = photo.decode(bytes, { maxPixels: 4800 });
```

Try the [live demo](https://xdsopl.github.io/photo/) in the browser, or serve the [index.html](index.html) page locally, for example with:

```
python3 -m http.server
```

```make check``` also verifies with Node that ```photo.wasm``` produces the same results as the native encoder and decoder, byte for byte and pixel for pixel.
That needs floating point without the parts of ```-ffast-math``` that change results: reassociation, reciprocals instead of division and fused multiply-add.

### Compared to DWT

PSNR of the 640x488 picture of [rick.photo](rick.photo) at the same number of bytes:

| Bytes | DWT (CDF 5/3) | PHOTO (CDF 9/7) |
|------:|--------------:|----------------:|
|  2048 |      27.89 dB |        28.33 dB |
|  5380 |      31.20 dB |        32.13 dB |
| 16384 |      35.97 dB |        37.10 dB |
| 65536 |      42.72 dB |        43.95 dB |

The 9/7 wavelet is scaled to the gains of the integer 5/3 wavelet, a gain of 1 in the lowpass and 2 in the highpass, as the bit-plane coder expects those: one bit plane less for each finer level.
That holds from level to level, but not within one: a coefficient of the HH subband is worth only half as much after the inverse as one of HL or LH, and those near the edges differ too.
So each coefficient is weighted by its norm, what the inverse makes of a coefficient of one, before it is rounded, and unweighted after decoding.

### References

* Run-length encodings  
by Solomon W. Golomb - 1966
* Image coding using wavelet transform  
by M. Antonini, M. Barlaud, P. Mathieu and I. Daubechies - 1992
* Factoring wavelet transforms into lifting steps  
by Ingrid Daubechies and Wim Sweldens - 1996
