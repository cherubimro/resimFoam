# man — manual pages for the resimFoam tools

Man pages in plain troff format (man(7) macros, without groff extensions) for
the binary files provided by this repository.

```
man/man1/resimCryptoTest.1    sealed-box encryption self-test and -genkey
man/man1/resimInit.1          window case initializer (all replay modes)
man/man1/pimpleFoamPrecise.1  strict-0 solver: options, PIMPLE dict flags,
                              OMP_NUM_THREADS same-width law
man/man5/resimExtract.5       the resimWindow extraction dictionary format
```

## Reading without installation

```sh
man -l man/man1/resimInit.1
man -l man/man1/pimpleFoamPrecise.1
```

## INSTALL

One line: `sudo cp man/man1/*.1 /usr/local/share/man/man1/` (or add the
repository's `man/` directory to `MANPATH`, for example `export
MANPATH="$PWD/man:$MANPATH"`, after which plain `man resimInit` works).

## Convention for future tools

One page for each installed binary, section 1, file `man/man1/<tool>.1`:

- `.TH <TOOL> 1 "<month year>" "resimFoam" "resimFoam Manual"` - Sections in
order: NAME, SYNOPSIS, DESCRIPTION, OPTIONS, followed by tool-specific
sections (dictionary flags, recipes, ...), EXAMPLES, EXIT STATUS, SEE ALSO,
NOTES. - The content is based on the tool's actual output `-help`, plus the
provided documentation\(emregenerate the OPTIONS list whenever the options
change ( `<tool> -help` ) and keep the semantics of the dictionary flags
synchronized with the `getOrDefault` sites in the source. - Escape hyphens in
options as `\-`; validate before committing:

```sh
groff -mandoc -Tutf8 man/man1/<tool>.1 > /dev/null   # must be silent
man -l man/man1/<tool>.1                              # must exit 0
```
