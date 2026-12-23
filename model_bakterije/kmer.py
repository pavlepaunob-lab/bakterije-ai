"""Zajednicke funkcije: citanje FASTA fajlova i pretvaranje DNK u k-mer frekvencije."""
from pathlib import Path

import numpy as np

K = 4
_KOD = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _KOD[ord(_b)] = _i
    _KOD[ord(_b.lower())] = _i


def _rc_permutacija(k=K):
    """Za svaki k-mer indeks vraca indeks njegovog reverznog komplementa."""
    n = 4 ** k
    perm = np.zeros(n, dtype=np.int64)
    for idx in range(n):
        cifre = [(idx >> (2 * j)) & 3 for j in range(k)]  # od poslednje baze ka prvoj
        rc = 0
        for c in cifre:
            rc = rc * 4 + (3 - c)
        perm[idx] = rc
    return perm


_RC = _rc_permutacija()


def ucitaj_fasta(putanja):
    """Vraca listu (naziv, sekvenca) za sve zapise u FASTA fajlu."""
    zapisi, naziv, delovi = [], None, []
    with open(putanja, "r", encoding="utf-8", errors="replace") as f:
        for linija in f:
            linija = linija.strip()
            if not linija:
                continue
            if linija.startswith(">"):
                if naziv is not None:
                    zapisi.append((naziv, "".join(delovi)))
                naziv, delovi = linija[1:], []
            else:
                delovi.append(linija)
    if naziv is not None:
        zapisi.append((naziv, "".join(delovi)))
    return zapisi


def ucitaj_folder(folder):
    zapisi = []
    for p in sorted(Path(folder).glob("*.fasta")):
        zapisi.extend(ucitaj_fasta(p))
    return zapisi


def kodiraj(sekvenca):
    """DNK tekst -> niz kodova 0..3 (A,C,G,T), 4 za sve ostalo."""
    return _KOD[np.frombuffer(sekvenca.encode("ascii", errors="replace"), dtype=np.uint8)]


def osobine(kodovi):
    """Jedan fragment (niz kodova) -> 256 vrednosti: koren frekvencije svakog 4-mera, nezavisno od lanca."""
    if len(kodovi) < K:
        return np.zeros(4 ** K)
    idx = np.zeros(len(kodovi) - K + 1, dtype=np.int64)
    ispravno = np.ones(len(kodovi) - K + 1, dtype=bool)
    for j in range(K):
        deo = kodovi[j: len(kodovi) - K + 1 + j]
        idx = idx * 4 + np.minimum(deo, 3)
        ispravno &= deo < 4
    brojevi = np.bincount(idx[ispravno], minlength=4 ** K).astype(np.float64)
    brojevi = brojevi + brojevi[_RC]
    ukupno = brojevi.sum()
    return np.sqrt(brojevi / ukupno) if ukupno > 0 else brojevi


def fragmenti(kodovi, duzina):
    """Deli niz kodova na uzastopne fragmente bez preklapanja."""
    n = len(kodovi) // duzina
    return [kodovi[i * duzina:(i + 1) * duzina] for i in range(n)]


def gc_udeo(kodovi):
    ispravni = kodovi[kodovi < 4]
    if len(ispravni) == 0:
        return 0.0
    return float(np.mean((ispravni == 1) | (ispravni == 2)))
