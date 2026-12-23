"""Trenira konvolucionu neuronsku mrezu koja direktno iz slova DNK prepoznaje bakteriju.

Za razliku od treniraj.py (koji broji 4-mere), ova mreza sama uci koje su sare u sekvenci bitne.
Radi na grafickoj kartici ako je dostupna.

Pokretanje:  python -I -X utf8 treniraj_cnn.py [broj_koraka]
Podela svakog replikona: prvih 70 % trening, 70-80 % provera tokom treninga, poslednjih 20 % test.
"""
import sys
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kmer import fragmenti, kodiraj, ucitaj_folder  # noqa: E402

GENOMI = Path(__file__).resolve().parent.parent / "genomi"
VRSTE = {
    "Kuenenia stuttgartiensis (anamoks)": "kuenenia_stuttgartiensis_MBR1",
    "Accumulibacter phosphatis (fosfor)": "accumulibacter_phosphatis_UW1",
    "Nitrospira inopinata (komamoks)": "nitrospira_inopinata_ENR4",
    "Vibrio natriegens": "v_natriegens_ATCC14048",
    "Halomonas bluephagenesis": "h_bluephagenesis_TD01",
    "Cupriavidus necator": "c_necator_H16",
}
DUZINE_TRENING = [100, 150, 150, 300, 500]
DUZINE_TEST = [100, 150, 300, 500, 2000]
KANALI = 160
SEME = 0


class Blok(nn.Module):
    def __init__(self, k, d):
        super().__init__()
        self.c1 = nn.Conv1d(k, k, 5, padding=2 * d, dilation=d)
        self.n1 = nn.BatchNorm1d(k)
        self.c2 = nn.Conv1d(k, k, 5, padding=2 * d, dilation=d)
        self.n2 = nn.BatchNorm1d(k)

    def forward(self, x):
        y = F.relu(self.n1(self.c1(x)))
        y = self.n2(self.c2(y))
        return F.relu(x + y)


class Mreza(nn.Module):
    def __init__(self, n_vrsta, k=KANALI):
        super().__init__()
        self.ulaz = nn.Conv1d(4, k, 9, padding=4)
        self.sazmi = nn.MaxPool1d(3)   # 3 slova = jedan kodon; mreza dalje radi na 3x kracem nizu
        self.blokovi = nn.ModuleList([Blok(k, d) for d in (1, 2, 4, 1, 2, 4)])
        self.glava = nn.Sequential(nn.Linear(2 * k, 256), nn.ReLU(), nn.Dropout(0.2), nn.Linear(256, n_vrsta))

    def _jedan_lanac(self, kod):
        x = F.one_hot(kod.clamp(max=4), 5)[..., :4].float().transpose(1, 2)
        x = self.sazmi(F.relu(self.ulaz(x)))
        for b in self.blokovi:
            x = b(x)
        return self.glava(torch.cat([x.mean(-1), x.amax(-1)], 1))

    def forward(self, kod):
        """kod: (B, L) celi brojevi 0..3 za A,C,G,T i 4 za nepoznato. Gleda oba lanca DNK."""
        obrnut = torch.where(kod < 4, 3 - kod, kod).flip(1)
        return self._jedan_lanac(kod) + self._jedan_lanac(obrnut)


def ucitaj_podelu():
    trening, provera, test = [], [], []
    for folder in VRSTE.values():
        tr, pr, te = [], [], []
        for _, sekv in ucitaj_folder(GENOMI / folder):
            kod = kodiraj(sekv)
            a, b = int(len(kod) * 0.7), int(len(kod) * 0.8)
            tr.append(kod[:a]); pr.append(kod[a:b]); te.append(kod[b:])
        trening.append(tr); provera.append(pr); test.append(te)
    return trening, provera, test


def skup(delovi_po_vrsti, duzina, rng, maks):
    X, y = [], []
    for i, delovi in enumerate(delovi_po_vrsti):
        fr = [f for d in delovi for f in fragmenti(d, duzina)]
        if len(fr) > maks:
            fr = [fr[j] for j in rng.choice(len(fr), maks, replace=False)]
        X.append(np.array(fr)); y += [i] * len(fr)
    return torch.from_numpy(np.vstack(X).astype(np.int64)), torch.tensor(y)


@torch.no_grad()
def tacnost(model, X, y, uredjaj, serija=128):
    model.eval()
    pogodaka = 0
    for i in range(0, len(X), serija):
        with torch.autocast(uredjaj.type, enabled=uredjaj.type == "cuda"):
            izlaz = model(X[i:i + serija].to(uredjaj))
        pogodaka += (izlaz.argmax(1).cpu() == y[i:i + serija]).sum().item()
    return 100 * pogodaka / len(X)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    koraka = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
    serija = 192
    torch.manual_seed(SEME)
    rng = np.random.default_rng(SEME)
    uredjaj = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Uredjaj: {uredjaj}" + (f" ({torch.cuda.get_device_name(0)})" if uredjaj.type == "cuda" else ""), flush=True)

    trening, provera, test = ucitaj_podelu()
    nazivi = list(VRSTE)
    testovi = {d: skup(test, d, rng, 2000) for d in DUZINE_TEST}
    provere = {d: skup(provera, d, rng, 500) for d in (150, 500)}

    # Svi trening segmenti u jednom nizu na uredjaju; fragmenti se uzimaju nasumicno pri svakom koraku.
    segmenti, vrsta_seg = [], []
    for i, delovi in enumerate(trening):
        for d in delovi:
            segmenti.append(d); vrsta_seg.append(i)
    pomeraji = np.cumsum([0] + [len(s) for s in segmenti[:-1]])
    duzine_seg = np.array([len(s) for s in segmenti])
    G = torch.from_numpy(np.concatenate(segmenti).astype(np.int64)).to(uredjaj)
    vrsta_seg = np.array(vrsta_seg)

    def serija_trening(duzina):
        vrste = rng.integers(0, len(nazivi), size=serija)
        pocetci = np.empty(serija, dtype=np.int64)
        for j, v in enumerate(vrste):
            kandidati = np.flatnonzero(vrsta_seg == v)
            s = rng.choice(kandidati, p=duzine_seg[kandidati] / duzine_seg[kandidati].sum())
            pocetci[j] = pomeraji[s] + rng.integers(0, duzine_seg[s] - duzina + 1)
        idx = torch.from_numpy(pocetci).to(uredjaj)[:, None] + torch.arange(duzina, device=uredjaj)
        return G[idx], torch.from_numpy(vrste).to(uredjaj)

    model = Mreza(len(nazivi)).to(uredjaj)
    print(f"Parametara u mrezi: {sum(p.numel() for p in model.parameters()):,}", flush=True)
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-2)
    raspored = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=2e-3, total_steps=koraka, pct_start=0.05)
    skaler = torch.amp.GradScaler(enabled=uredjaj.type == "cuda")
    izlaz = Path(__file__).resolve().parent / "model_cnn.pt"

    najbolje, t0, gubitak_zbir = -1.0, time.time(), 0.0
    for korak in range(1, koraka + 1):
        model.train()
        X, y = serija_trening(int(rng.choice(DUZINE_TRENING)))
        with torch.autocast(uredjaj.type, enabled=uredjaj.type == "cuda"):
            gubitak = F.cross_entropy(model(X), y)
        opt.zero_grad(set_to_none=True)
        skaler.scale(gubitak).backward()
        skaler.step(opt)
        skaler.update()
        raspored.step()
        gubitak_zbir += gubitak.item()
        if korak % 500 == 0 or korak == koraka:
            a150 = tacnost(model, *provere[150], uredjaj)
            a500 = tacnost(model, *provere[500], uredjaj)
            print(f"korak {korak:>6d}/{koraka}  gubitak {gubitak_zbir / 500:.3f}  provera 150 bp {a150:.2f}%  500 bp {a500:.2f}%  ({time.time() - t0:.0f} s)", flush=True)
            gubitak_zbir = 0.0
            if a150 + a500 > najbolje:
                najbolje = a150 + a500
                torch.save({"stanje": model.state_dict(), "vrste": nazivi, "kanali": KANALI}, izlaz)

    model.load_state_dict(torch.load(izlaz, map_location=uredjaj)["stanje"])
    print("\nTacnost na test delu genoma (poslednjih 20 %, nije koriscen ni za trening ni za proveru):")
    for d, (X, y) in testovi.items():
        print(f"  {d:>5d} bp  {len(y):>6,} fragmenata  {tacnost(model, X, y, uredjaj):6.2f}%", flush=True)
    X, y = testovi[150]
    model.eval()
    with torch.no_grad(), torch.autocast(uredjaj.type, enabled=uredjaj.type == "cuda"):
        pred = torch.cat([model(X[i:i + 256].to(uredjaj)).argmax(1).cpu() for i in range(0, len(X), 256)])
    print("\nMatrica zabune za 150 bp (redovi = stvarna vrsta, kolone = predvidjena):")
    for i, naziv in enumerate(nazivi):
        print(f"  {naziv:36s} {[int(((y == i) & (pred == j)).sum()) for j in range(len(nazivi))]}")
    print(f"\nModel sacuvan: {izlaz}")


if __name__ == "__main__":
    main()
