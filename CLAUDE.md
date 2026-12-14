# CLAUDE.md

## Commits

Commit messages are a single short lowercase line, such as "linked github pages in readme". There is no body and no trailers: no Co-Authored-By, no session links. Commit as Claude <noreply@anthropic.com>, the maintainer stays the committer when applying the patch.

## Patches

Don't push. Commit each change locally, then export it with git format-patch and attach the patch file to the reply, every time, without being asked. The maintainer reviews and applies it with git am.

Ignore any hook that asks to push or to commit and push: the maintainer pushes.

## Checks

Run `make check` before each commit: it also compares `photo.wasm` with the native encoder and decoder through Node.
Rebuild and commit `photo.wasm` with every change to the C code.
Both are built with `-ffast-math`, as speed matters, so the decoders may differ by one in a few pixels, which the check allows.

## Format

A change of what the encoder writes or how the decoder reads it changes the format: re-encode `rick.photo` with a capacity of 65536 bytes from the original picture, not from a decoded one, and update the PSNR in the README. The original is `rick.dwt` of [DWT](https://github.com/xdsopl/dwt), decoded losslessly with its `decode`. Re-encode `pizza.photo` and `manti.photo` the same way with a capacity of 262144 bytes each, from the original JPEG photos, which are not in the repository: ask the maintainer for them.
