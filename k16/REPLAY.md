# Numerical replay at order 16

Run the two Python checks in the top-level README first. SHA256SUMS.txt in the archive root covers the distributed files before verification. The checker writes verified-combined16.log in the working directory.

To evaluate the supplied combined map with an empty cache, use Linux x86-64, a C++20 compiler and nauty 2.9.3. Build nauty in deps/nauty_tls with ./configure --enable-wordsize=64 --enable-tls and make nauty.a. Run the following from k16 with a previously unused memo filename. Allow several GB of memory and substantially more time than for certificate verification.

```sh
g++ -std=c++20 -O3 -pthread -I deps/nauty_tls \
    parallel_combined_evaluate_ladder6_n10four_bounded.cpp \
    deps/nauty_tls/nauty.a -o evaluate
./evaluate 16 6 fresh.memo k16-scaled.memo.trans/combined-r15-N16-e16 16
```

The expected line is `FULL_COMBINED N=16 B=34 normalized_residue=32768 modulus=2^16`. This run reuses the transition map. The archive includes the map generator sources and the working derivation in METHOD.md. Intermediate experiments in the derivation are dated. The final result supersedes provisional statements.
