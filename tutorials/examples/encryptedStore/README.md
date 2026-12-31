# An encrypted store

The source encrypts every table it records with a public key (libsodium sealed box); only the
holder of the private key can build the window. `resimCryptoTest -genkey` prints a keypair once;
the public key goes into the resimExtract dictionary; `resimInit` finds the encrypted store and
reads the private key from its input (it prompts on a terminal). Needs resimFoam built with
libsodium: `export FOAM_USE_SODIUM=1 && ./Allwmake` (libsodium-dev); without it the example stops
and says so.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- source: `encrypt true; publicKey "<base64>";` in the resimExtract dictionary
- `resimInit ... < private.key`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 5 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
