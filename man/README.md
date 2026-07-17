# man — manual pages for the resimFoam tools

Plain troff man pages (man(7) macros, no groff extensions) for the
binaries shipped by this repository.

```
man/man1/resimInit.1          window case initializer (all replay modes)
man/man1/pimpleFoamPrecise.1  strict-0 solver: options, PIMPLE dict flags,
                              OMP_NUM_THREADS same-width law
```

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
