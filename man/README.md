# man — manual pages for the resimFoam tools

Plain troff man pages (man(7) macros, no groff extensions) for the
binaries shipped by this repository.

```
man/man1/resimInit.1          window case initializer (all replay modes)
man/man1/pimpleFoamPrecise.1  strict-0 solver and window replay solver:
                              options, PIMPLE dict flags, the 1.2 replay
                              keys, OMP_NUM_THREADS same-width law
man/man1/resimExtract.1       the extraction function object: region, keys
man/man1/resimCompare.1       strict-0 verdict and statistics comparator
man/man1/resimCorotCase.1     the co-rotating replay case of a rotating window
man/man1/resimOuterMap.1      mode-2 outer-face map onto the outer-flux table
man/man1/resimPotential.1     mode-2 band vector-potential codec
man/man1/resimQuantize.1      block-float quantization of a stored table
man/man1/resimStatic.1        a stored table replaced by its time mean
```

Tools without a page here: `resimWindowPhi`, `resimRotorFrame`, the codecs
`resimCodec3p`, `resimCodec3n`, `resimCodec2a` (see `tools/README.md`),
`resimCryptoTest`, and the test tools `resimCoarsenMesh`, `resimRecipeTest`,
`resimRimFaceCheck` (see `tests/README.md`); `<tool> -help` lists their
options. `Allwmake` also generates pages from the built tools' `-help`
(`doc/make-manpages.sh`) and installs them in `$HOME/.local/share/man/man1`.
The pages under `doc/man1` are such a generated copy, made from the 1.2
tools (OpenFOAM v2512, 2026-12-02), including the tools without a page here.

## Reading without installing

```sh
man -l man/man1/resimInit.1
man -l man/man1/pimpleFoamPrecise.1
```

## INSTALL

One line: `sudo cp man/man1/*.1 /usr/local/share/man/man1/` (or add the
repo's `man/` directory to `MANPATH`, e.g. `export MANPATH="$PWD/man:$MANPATH"`,
after which plain `man resimInit` works).

## Convention for future tools

One page per installed binary, section 1, file `man/man1/<tool>.1`:

- `.TH <TOOL> 1 "<month year>" "resimFoam" "resimFoam Manual"`
- Sections in order: NAME, SYNOPSIS, DESCRIPTION, OPTIONS, then
  tool-specific sections (dictionary flags, recipes, ...), EXAMPLES,
  EXIT STATUS, SEE ALSO, NOTES.
- Content is written from the tool's actual `-help` output plus the
  shipped docs — regenerate the OPTIONS list whenever options change
  (`<tool> -help`), and keep dictionary-flag semantics in sync with the
  `getOrDefault` sites in the source.
- Escape option hyphens as `\-`; validate before committing:

```sh
groff -mandoc -Tutf8 man/man1/<tool>.1 > /dev/null   # must be silent
man -l man/man1/<tool>.1                              # must exit 0
```
