"""Osnovni pregled bakterijskog genoma iz GenBank fajla.

Upotreba:  python -I -X utf8 pregled_genoma.py <putanja_do_.gb>
"""
import sys
from collections import Counter

from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

# Kljucne reci u anotaciji proizvoda koje ukazuju na biosintezu sekundarnih metabolita
KLJUCNE = {
    "poliketid sintaze (PKS)": ["polyketide synthase", "ketosynthase", "ketoacyl synthase"],
    "neribozomalne peptid sintetaze (NRPS)": ["non-ribosomal peptide", "nonribosomal peptide"],
    "aktinorodin": ["actinorhodin"],
    "undecilprodigiozin": ["undecylprodigiosin", "prodigiosin"],
    "terpen sintaze/ciklaze": ["terpene synthase", "terpene cyclase", "geosmin"],
    "siderofori": ["siderophore", "desferrioxamine"],
    "beta-laktamaze (rezistencija)": ["beta-lactamase"],
    "efluks/transport lekova": ["drug resistance transporter", "multidrug"],
}


def main(putanja):
    sys.stdout.reconfigure(encoding="utf-8")
    for zapis in SeqIO.parse(putanja, "genbank"):
        duzina = len(zapis.seq)
        tipovi = Counter(f.type for f in zapis.features)
        cds = [f for f in zapis.features if f.type == "CDS"]
        pseudo = [f for f in cds if "pseudo" in f.qualifiers or "pseudogene" in f.qualifiers]
        kodirajuce_bp = sum(len(f.location) for f in cds)
        proizvodi = [f.qualifiers.get("product", [""])[0] for f in cds]
        hipoteticki = sum(1 for p in proizvodi if "hypothetical" in p.lower())

        print(f"Zapis:            {zapis.id}  {zapis.description}")
        print(f"Topologija:       {zapis.annotations.get('topology', '?')}")
        print(f"Duzina:           {duzina:,} bp")
        print(f"GC sadrzaj:       {gc_fraction(zapis.seq) * 100:.2f} %")
        print(f"Geni:             {tipovi.get('gene', 0):,}")
        print(f"CDS (proteini):   {len(cds):,}  (od toga pseudogena: {len(pseudo)})")
        print(f"rRNA / tRNA:      {tipovi.get('rRNA', 0)} / {tipovi.get('tRNA', 0)}")
        print(f"Kodirajuci udeo:  {kodirajuce_bp / duzina * 100:.1f} %")
        print(f"Prosecan CDS:     {kodirajuce_bp / max(len(cds), 1):.0f} bp")
        print(f"Hipoteticki:      {hipoteticki:,} ({hipoteticki / max(len(cds), 1) * 100:.1f} % CDS)")
        print()
        print("Geni vezani za sekundarni metabolizam i rezistenciju (po anotaciji proizvoda):")
        for naziv, reci in KLJUCNE.items():
            pogoci = [f for f, p in zip(cds, proizvodi) if any(r in p.lower() for r in reci)]
            primeri = ", ".join(
                f.qualifiers.get("locus_tag", ["?"])[0] for f in pogoci[:5]
            )
            print(f"  {naziv:42s} {len(pogoci):4d}   {primeri}")
        print()


if __name__ == "__main__":
    main(sys.argv[1])
