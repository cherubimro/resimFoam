/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM.

    resimFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    resimFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with resimFoam.  If not, see <http://www.gnu.org/licenses/>.

Application
    resimCryptoTest

Description
    Round-trip self-test for the sodiumCrypto sealed-box store encryption
    (libsodium crypto_box_seal).  Deterministic gates, no golden file:

      1. generateKeypair yields a 32-byte X25519 keypair
      2. base64 encode/decode of the public key round-trips
      3. encryptToFile writes a recognisable sealed box
      4. decryptFromFile with the right keypair recovers the plaintext
         BYTE-FOR-BYTE
      5. decrypt with the WRONG keypair does NOT recover it (confidentiality)

    Exit 0 iff every gate passes; exit 2 if the library was built without
    FOAM_USE_SODIUM (encryption compiled to no-ops).

    With -genkey the self-test is skipped: a fresh X25519 keypair is
    generated and printed base64-encoded, once, never written to disk.
    The public key goes into the resimExtract dict (encrypt/publicKey);
    resimInit prompts for the private key when it meets an encrypted store.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "OSspecific.H"
#include "sodiumCrypto.H"

#include <cstdint>
#include <vector>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Round-trip self-test for sodiumCrypto sealed-box encryption "
        "(the resimFoam store-encryption codec)."
    );
    argList::noParallel();
    argList::noFunctionObjects();
    argList::addBoolOption
    (
        "genkey",
        "Generate a fresh X25519 keypair and print both halves base64: the "
        "PUBLIC key goes into the resimExtract dict (encrypt/publicKey), the "
        "PRIVATE key is what resimInit prompts for at replay.  Printed once, "
        "never written to disk -- store the private key securely."
    );
    argList::addBoolOption
    (
        "wrongkey",
        "Confidentiality sub-check: after the round-trip, decrypt with the "
        "WRONG keypair.  sodiumCrypto hard-aborts on failure (uncatchable), so "
        "validate-crypto.sh runs this as a subprocess and treats the non-zero "
        "abort exit as the PASS."
    );
    argList args(argc, argv, false, false, /*initialise*/false);

    if (!sodiumCrypto::available())
    {
        Info<< "sodiumCrypto: NOT AVAILABLE -- libresimFoam was built without"
               " FOAM_USE_SODIUM,\n  so the encryption is compiled to no-ops."
               "  Rebuild with FOAM_USE_SODIUM=1 (needs libsodium-dev)." << endl;
        return 2;
    }
    sodiumCrypto::initialize();

    if (args.found("genkey"))
    {
        std::vector<uint8_t> pub, priv;
        if (!sodiumCrypto::generateKeypair(pub, priv))
        {
            Info<< "resimCryptoTest -genkey: keypair generation FAILED" << endl;
            return 1;
        }
        const std::string pubB64 = sodiumCrypto::toBase64(pub);
        const std::string privB64 = sodiumCrypto::toBase64(priv);

        Info<< "Public key:  " << pubB64.c_str() << nl
            << "Private key: " << privB64.c_str() << nl << nl
            << "Extraction (resimExtract dict on the source case):" << nl
            << "    encrypt    true;" << nl
            << "    publicKey  \"" << pubB64.c_str() << "\";" << nl
            << "Replay: resimInit detects the encrypted store and prompts"
               " for the private key." << nl
            << "The keypair is shown ONCE and never written to disk --"
               " store the private key securely." << endl;
        return 0;
    }

    label fails = 0;
    auto gate = [&](const string& name, const bool ok)
    {
        Info<< "  " << (ok ? "PASS" : "FAIL") << ": " << name << endl;
        if (!ok) ++fails;
    };

    // 1. keypair
    std::vector<uint8_t> pub, priv;
    const bool kok = sodiumCrypto::generateKeypair(pub, priv);
    gate("generateKeypair -> 32-byte X25519 keypair",
         kok && pub.size() == 32 && priv.size() == 32);

    // 2. base64 round-trip of the (shareable) public key
    const std::string b64 = sodiumCrypto::toBase64(pub);
    gate("public key base64 encode/decode round-trips",
         sodiumCrypto::fromBase64(b64) == pub);

    // 3. encrypt a non-trivial payload
    std::vector<uint8_t> data(20000);
    forAll(data, i) data[i] = uint8_t((i*37 + 11) & 0xff);
    const fileName enc("/tmp/resimCryptoTest-" + name(pid()) + ".enc");
    sodiumCrypto::encryptToFile(enc, data, pub);
    gate("encryptToFile writes a sealed box", sodiumCrypto::isEncryptedFile(enc));

    // 4. decrypt with the right keypair -> byte-exact plaintext
    const std::vector<uint8_t> rec = sodiumCrypto::decryptFromFile(enc, pub, priv);
    gate("decrypt with correct keypair recovers plaintext byte-for-byte",
         rec == data);

    // 5. confidentiality (subprocess-only, -wrongkey): decrypt with a DIFFERENT
    //    keypair.  sodiumCrypto hard-aborts on failure (abort(FatalError),
    //    uncatchable in-process), so validate-crypto.sh runs this branch as a
    //    subprocess and treats the non-zero abort exit as the PASS.  If control
    //    returns here, the wrong key DECRYPTED -> confidentiality is broken.
    if (args.found("wrongkey"))
    {
        std::vector<uint8_t> wpub, wpriv;
        sodiumCrypto::generateKeypair(wpub, wpriv);
        (void)sodiumCrypto::decryptFromFile(enc, wpub, wpriv);   // aborts here
        Info<< "  FAIL: wrong keypair DECRYPTED the sealed box"
               " (confidentiality broken)" << endl;
        rm(enc);
        return 1;
    }

    rm(enc);

    Info<< "resimCryptoTest: " << (fails == 0 ? "ALL PASS" : "FAILURES")
        << " (" << fails << " failed)" << endl;

    return fails == 0 ? 0 : 1;
}


// ************************************************************************* //
