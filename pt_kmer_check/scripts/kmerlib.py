"""
kmerlib.py
----------
Shared helpers for the PT parent vs HiLo k-mer check: 2-bit encoding of DNA, canonical 31-mer codes (uint64),
low-complexity masking, sorted-array membership and simple FASTA/FASTQ readers.

Canonical k-mer = the numerically smaller of the forward and reverse-complement codes with A=0, C=1, G=2, T=3,
which is the same as the lexicographically smaller string, so it matches KMC's canonical k-mers.
Date: 2026-12-17
"""
import gzip
import numpy as np

K_DEFAULT = 31
_LUT = np.full(256, 4, dtype=np.uint8)
for _c, _v in zip(b'ACGTacgt', [0, 1, 2, 3, 0, 1, 2, 3]):
    _LUT[_c] = _v


def encode_batch(seqs, min_len):
    """List of bytes -> (n, L) uint8 matrix of 0-3 (4 = N/other/padding). Sequences shorter than min_len stay in the
    batch but yield no valid k-mers."""
    L = max(max((len(s) for s in seqs), default=0), min_len)
    buf = b''.join(s[:L].ljust(L, b'N') for s in seqs)
    return _LUT[np.frombuffer(buf, dtype=np.uint8)].reshape(len(seqs), L)


def kmer_codes(B, k=K_DEFAULT, hp=0):
    """B: (n, L) uint8 from encode_batch. Returns canonical codes (n, W) uint64 and a validity mask (n, W) where
    W = L - k + 1. A k-mer is invalid if it holds a non-ACGT base, or (hp > 0) a homopolymer run of >= hp bases
    (poly-A tails and other low-complexity sequence that is never in the genome as such)."""
    n, L = B.shape
    W = L - k + 1
    if W <= 0:
        return np.zeros((n, 0), np.uint64), np.zeros((n, 0), bool)
    b = (B & 3).astype(np.uint64)
    F = np.zeros((n, W), np.uint64)
    R = np.zeros((n, W), np.uint64)
    for i in range(k):
        F = (F << np.uint64(2)) | b[:, i:i + W]
        R |= (np.uint64(3) - b[:, i:i + W]) << np.uint64(2 * i)
    C = np.minimum(F, R)
    bad = np.zeros((n, L + 1), np.int32)
    bad[:, 1:] = np.cumsum(B == 4, axis=1)
    valid = (bad[:, k:k + W] - bad[:, 0:W]) == 0
    if hp and hp <= k:
        eq = np.zeros((n, L), np.int32)
        eq[:, 1:] = (B[:, 1:] == B[:, :-1]) & (B[:, 1:] != 4)
        ce = np.zeros((n, L + 1), np.int32)
        ce[:, 1:] = np.cumsum(eq, axis=1)
        # run of hp equal bases starting at j  <=>  eq[j+1 .. j+hp-1] all 1
        Wh = L - hp + 1
        hstart = (ce[:, hp:hp + Wh] - ce[:, 1:1 + Wh]) == (hp - 1)
        ch = np.zeros((n, Wh + 1), np.int32)
        ch[:, 1:] = np.cumsum(hstart, axis=1)
        span = k - hp + 1                          # run starts inside the k-mer at offsets 0 .. k-hp
        valid &= (ch[:, span:span + W] - ch[:, 0:W]) == 0
    return C, valid


def seq_kmers(seq, k=K_DEFAULT, hp=0):
    """Unique canonical k-mer codes of one sequence (bytes or str)."""
    if isinstance(seq, str):
        seq = seq.encode()
    if len(seq) < k:
        return np.zeros(0, np.uint64)
    C, v = kmer_codes(encode_batch([seq], k), k, hp)
    return np.unique(C[v])


def strings_to_codes(lines, k=K_DEFAULT):
    """Fixed-start k-mer strings (bytes, first k chars used) -> canonical codes."""
    B = _LUT[np.frombuffer(b''.join(l[:k] for l in lines), dtype=np.uint8)].reshape(len(lines), k)
    C, v = kmer_codes(B, k, 0)
    return C[:, 0][v[:, 0]]


def member(sorted_arr, q):
    """Boolean membership of q in a sorted uint64 array."""
    if len(sorted_arr) == 0:
        return np.zeros(q.shape, bool)
    i = np.searchsorted(sorted_arr, q)
    i[i == len(sorted_arr)] = 0
    return sorted_arr[i] == q


def open_text(path, mode='rb'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def read_fasta(path):
    """Yields (name, sequence bytes). Name = first word of the header."""
    name, parts = None, []
    with open_text(path) as f:
        for line in f:
            if line.startswith(b'>'):
                if name is not None:
                    yield name, b''.join(parts)
                name, parts = line[1:].split()[0].decode(), []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, b''.join(parts)


def read_fastq_batches(path, batch):
    """Yields lists of (name bytes, sequence bytes)."""
    out = []
    with open_text(path) as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline().rstrip(b'\r\n')
            f.readline(); f.readline()
            out.append((h[1:].split()[0], s))
            if len(out) >= batch:
                yield out
                out = []
    if out:
        yield out


_COMP = bytes.maketrans(b'ACGTNacgtn', b'TGCANtgcan')


def revcomp(s):
    return s.translate(_COMP)[::-1]
