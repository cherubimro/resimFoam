#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# Validate the sodiumCrypto sealed-box store encryption (libsodium).  Needs
# libresimFoam + resimCryptoTest built with FOAM_USE_SODIUM=1 (libsodium-dev).
#   sh tools/validate-crypto.sh          # exits 0 iff both gates pass
#------------------------------------------------------------------------------
set -u
command -v resimCryptoTest >/dev/null 2>&1 || {
    echo "ERROR: resimCryptoTest not on PATH -- build applications/resimCryptoTest with FOAM_USE_SODIUM=1" >&2
    exit 2; }

pass=0; fail=0
echo "### crypto round-trip (keygen + base64 + encrypt + decrypt byte-exact)"
resimCryptoTest; rc=$?
case "$rc" in
  0) echo "  PASS: round-trip recovers plaintext byte-for-byte"; pass=$((pass+1));;
  2) echo "  SKIP: libresimFoam built without FOAM_USE_SODIUM (encryption compiled out)"; exit 0;;
  *) echo "  FAIL: round-trip (exit $rc)"; fail=$((fail+1));;
esac
echo "### confidentiality (wrong key must be refused)"
resimCryptoTest -wrongkey >/dev/null 2>&1; rc=$?
if [ "$rc" -ne 0 ]; then echo "  PASS: wrong keypair refused (hard-abort, exit $rc)"; pass=$((pass+1))
else echo "  FAIL: wrong keypair DECRYPTED the sealed box"; fail=$((fail+1)); fi
echo "### crypto validation: $pass passed, $fail failed"
[ "$fail" -eq 0 ] && [ "$pass" -eq 2 ]
