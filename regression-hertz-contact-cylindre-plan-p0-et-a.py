"""
Extraction de P0, a et P(t) a partir de rapports Abaqus (.rpt) CPRESS,
contact cylindre-plan, modele de Hertz :

    p(x) = P0 * sqrt(1 - (x/a)^2)   pour |x| <= a,  0 sinon

Fonctionnement :
  1. lit les familles de fichiers CPRESS_<PHASE><nn>.rpt (initialisation, centrifu, vibra, final) ;
  2. dans chaque fichier, garde uniquement le DERNIER bloc de donnees ;
  3. ajustement PONDERE centre sur le pic de pression : seuls les points p > SEUIL_RELATIF*p_max
     (et x >= X_MIN_AJUST_MM) sont utilises, avec un poids w = (p/p_max)^POIDS_EXP ;
  4. a fixe UNIQUE pour toutes les phases = mediane de tous les ajustements libres ;
     puis P0 de chaque fichier par moindres carres ponderes lineaires ;
  5. charge lineique P(t) = Fn/L (integration et formule de Hertz) ;
  6. phases chainees sur un axe de temps unique (fichier 00 des phases suivantes retire) ;
  7. figures de controle par frame (profil mesure superpose au modele de Hertz).
"""

import glob
import os
import re

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# ----------------------------------------------------------------------
# Parametres a adapter
# ----------------------------------------------------------------------
DOSSIER = "."                                          # dossier contenant les .rpt
ORDRE_PHASES = ["initialisation_0", "centrifu_0", "vibra_0", "final_0"]    # ordre chronologique (prefixes exacts)
DT_PHASE = {"initialisation_0": 1.0, "centrifu_0": 1.0, "vibra_0": 1.0, "final_0": 1.0}   # pas de temps [s] par phase
DT_DEFAUT = 1.0

# Frames a controler : (phase, indice du fichier). Liste vide = aucune figure de controle.
FRAMES_CONTROLE = [("vibra_0", 4)]
CONTROLE_TOUTES_FRAMES = False   # True : une figure de controle pour chaque fichier

COL_X = 0                     # colonne X
COL_P = 1                     # colonne CPRESS
X_UNIT_TO_M = 1e-3            # x en mm dans le rapport -> metres
P_UNIT_TO_PA = 1e6            # CPRESS en MPa -> Pa

# --- Zone et poids de l'ajustement (focalisation sur le pic de pression) ---
X_MIN_AJUST_MM = 0.0          # ignore les points x < X_MIN (artefact de maillage pres de x = 0)
SEUIL_RELATIF = 0.25          # n'ajuste que p > 25 % de p_max (zone du pic)
POIDS_EXP = 1.0               # poids w = (p/p_max)^POIDS_EXP ; 0 = sans ponderation
MIN_POINTS = 4                # nb minimal de points pour ajuster
ECART_A_MAX = 0.20            # a libre rejete du calcul de la mediane si ecart > 20 %
A_MAX_MM = 10.0               # borne superieure de a pour l'ajustement libre [mm]
                              # (borne inferieure = plus grand x des points ajustes)

# Materiaux et geometrie (pour la formule P = pi R* P0^2 / E*)
E_CYL = 170e9      # [Pa]
NU_CYL = 0.3
NU_PLAN = 0.3
E_PLAN = 170e9     # [Pa] ; plan rigide : np.inf
R_CYL = 40e-3      # rayon du cylindre [m]

E_star = 1.0 / ((1 - NU_CYL**2) / E_CYL
                + ((1 - NU_PLAN**2) / E_PLAN if np.isfinite(E_PLAN) else 0.0))


# ----------------------------------------------------------------------
# Lecture d'un fichier .rpt : retourne le DERNIER bloc (x, p)
# ----------------------------------------------------------------------
def _est_nombre(s):
    """Nombres au format Abaqus : '0.', '99.329E-03', '800.544E-03', '.5'."""
    return re.fullmatch(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?", s) is not None


def lire_dernier_bloc(path):
    blocs, courant = [], []
    with open(path, "r") as f:
        for ligne in f:
            tokens = ligne.split()
            if len(tokens) == 2:
                if not _est_nombre(tokens[0]):      # entete "X _temp_N" -> nouveau bloc
                    if courant:
                        blocs.append(courant)
                    courant = []
                    continue
                else:
                    courant.append([float(t.replace("D", "E").replace("d", "e"))
                                    for t in tokens])
    if courant:
        blocs.append(courant)
    if not blocs:
        raise ValueError(f"Aucun bloc de donnees dans {path}")
    dernier = np.array(blocs[-1])
    return dernier[:, COL_X], dernier[:, COL_P]


# ----------------------------------------------------------------------
# Modele de Hertz
# ----------------------------------------------------------------------
def hertz_pressure(x, P0, a):
    x = np.asarray(x, dtype=float)
    p = np.zeros_like(x)
    inside = np.abs(x) <= a
    p[inside] = P0 * np.sqrt(1.0 - (x[inside] / a) ** 2)
    return p


# ----------------------------------------------------------------------
# Lecture d'une phase
# ----------------------------------------------------------------------
RE_NOM = re.compile(r"^CPRESS_([A-Za-z_]+?)(\d+)\.(?:rpt|txt)$")


def lire_phase(dossier, phase):
    """Liste triee de dicts (un par fichier exploitable)."""
    serie = []
    for path in glob.glob(os.path.join(dossier, f"CPRESS_{phase}*.rpt")):
        nom = os.path.basename(path)
        m = RE_NOM.match(nom)
        if not m or m.group(1) != phase:
            continue
        idx = int(m.group(2))
        x, p = lire_dernier_bloc(path)
        x, p = x * X_UNIT_TO_M, p * P_UNIT_TO_PA

        zone = x >= X_MIN_AJUST_MM * 1e-3          # x en metres ici
        if p.size == 0 or not zone.any() or p[zone].max() <= 0:
            print(f"  [ignore] {nom} : pas de contact dans la zone d'ajustement")
            continue
        pmax = p[zone].max()
        masque = zone & (p > SEUIL_RELATIF * pmax)
        if masque.sum() < MIN_POINTS:
            print(f"  [ignore] {nom} : {masque.sum()} points seulement")
            continue
        poids = (p[masque] / pmax) ** POIDS_EXP
        serie.append(dict(idx=idx, nom=nom, x_brut=x, p_brut=p,
                          x=x[masque], p=p[masque], w=poids))
    serie.sort(key=lambda s: s["idx"])
    return serie


# ----------------------------------------------------------------------
# Ajustements
# ----------------------------------------------------------------------
def ajustement_libre(serie):
    """Ajustement pondere libre (P0, a) sur chaque fichier."""
    for s in serie:
        x, p, w = s["x"], s["p"], s["w"]
        try:
            popt, _ = curve_fit(
                hertz_pressure, x, p,
                p0=[p.max(), min(2.0 * x.max(), 0.9 * A_MAX_MM * 1e-3)],
                sigma=1.0 / w, absolute_sigma=False,       # poids w -> sigma = 1/w
                bounds=([0, x.max() * 1.0001], [np.inf, A_MAX_MM * 1e-3]),
                maxfev=10000,
            )
            s["P0_libre"], s["a_libre"] = popt
        except (RuntimeError, ValueError):
            print(f"  [echec ajustement] {s['nom']}")
            s["P0_libre"], s["a_libre"] = np.nan, np.nan


def calculer_avec_a_fixe(serie, a_fixe):
    """P0 par moindres carres ponderes avec a fixe, puis qualite et charge P."""
    for s in serie:
        x, p, w = s["x"], s["p"], s["w"]
        f = np.sqrt(np.clip(1.0 - (x / a_fixe) ** 2, 0.0, None))
        den = np.sum(w * f**2)
        s["P0"] = np.sum(w * p * f) / den if den > 0 else np.nan
        s["a_fixe"] = a_fixe
        res = p - hertz_pressure(x, s["P0"], a_fixe)
        ss_tot = np.sum((p - p.mean()) ** 2)
        s["rmse"] = float(np.sqrt(np.mean(res**2)))
        s["r2"] = float(1 - np.sum(res**2) / ss_tot) if ss_tot > 0 else np.nan
        s["P_int"] = np.pi * s["P0"] * a_fixe / 2.0                 # integration du profil
        s["P_hertz"] = np.pi * R_CYL * s["P0"] ** 2 / E_star        # formule de Hertz
        s["coherence"] = a_fixe * E_star / (2 * R_CYL * s["P0"])    # ~1 si Hertz coherent


# ----------------------------------------------------------------------
# Figure de controle : profil mesure vs modele de Hertz pour une frame
# ----------------------------------------------------------------------
def tracer_frame(phase, s):
    a, P0 = s["a_fixe"], s["P0"]
    xmax = max(s["x_brut"].max(), a * 1.1)
    xx = np.linspace(0, xmax, 600)

    fig, (ax, axr) = plt.subplots(2, 1, figsize=(8, 7), sharex=True,
                                  gridspec_kw={"height_ratios": [3, 1]})
    ax.plot(s["x_brut"] * 1e3, s["p_brut"] / 1e6, ".", color="lightgray",
            label="mesure (points non utilises)")
    ax.scatter(s["x"] * 1e3, s["p"] / 1e6, s=20 + 80 * s["w"], color="tab:blue",
               zorder=3, label=f"points ajustes (taille = poids, p > {SEUIL_RELATIF*100:.0f} % de p_max)")
    ax.plot(xx * 1e3, hertz_pressure(xx, P0, a) / 1e6, "r-", lw=2,
            label=f"Hertz (a global) : P0 = {P0/1e6:.1f} MPa, a = {a*1e3:.3f} mm")
    if np.isfinite(s["a_libre"]):
        ax.plot(xx * 1e3, hertz_pressure(xx, s["P0_libre"], s["a_libre"]) / 1e6, "g--",
                label=f"ajustement libre : P0 = {s['P0_libre']/1e6:.1f} MPa, "
                      f"a = {s['a_libre']*1e3:.3f} mm")
    ax.set_ylabel("p [MPa]")
    ax.set_title(f"{s['nom']}   RMSE (zone ajustee) = {s['rmse']/1e6:.1f} MPa   R² = {s['r2']:.3f}")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    res = s["p"] - hertz_pressure(s["x"], P0, a)
    axr.axhline(0, color="k", lw=0.8)
    axr.plot(s["x"] * 1e3, res / 1e6, "o-", color="tab:blue")
    axr.set_ylabel("residu [MPa]")
    axr.set_xlabel("x [mm]")
    axr.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"controle_{phase}{s['idx']:02d}.png", dpi=200)
    return fig


# ----------------------------------------------------------------------
# Programme principal
# ----------------------------------------------------------------------
print(f"E* = {E_star/1e9:.2f} GPa   R = {R_CYL*1e3:.1f} mm")

# 1) lecture + ajustement libre de toutes les phases
phases = {}
for ph in ORDRE_PHASES:
    print(f"\n== {ph} ==")
    serie = lire_phase(DOSSIER, ph)
    if not serie:
        print("  aucune donnee exploitable (verifier le prefixe dans ORDRE_PHASES)")
        continue
    ajustement_libre(serie)
    phases[ph] = serie
    print(f"  {len(serie)} fichiers exploitables")

if not phases:
    raise SystemExit("Rien a tracer.")

# 2) a fixe UNIQUE : mediane de tous les ajustements libres (valeurs aberrantes rejetees)
tous_a = np.array([s["a_libre"] for serie in phases.values() for s in serie])
a_med = np.nanmedian(tous_a)
bons = np.abs(tous_a - a_med) <= ECART_A_MAX * a_med
A_FIXE = float(np.median(tous_a[bons])) if bons.any() else float(a_med)
print(f"\na fixe GLOBAL = {A_FIXE*1e3:.4f} mm  "
      f"(mediane de {bons.sum()}/{tous_a.size} ajustements libres, "
      f"etendue {np.nanmin(tous_a)*1e3:.3f} - {np.nanmax(tous_a)*1e3:.3f} mm)")

# 3) P0, P et qualite pour chaque phase avec le a global
for ph, serie in phases.items():
    calculer_avec_a_fixe(serie, A_FIXE)
    print(f"  {ph:7s}: P0 moyen = {np.nanmean([s['P0'] for s in serie])/1e6:6.1f} MPa | "
          f"P moyen = {np.nanmean([s['P_int'] for s in serie]):.3e} N/m | "
          f"R² moyen = {np.nanmean([s['r2'] for s in serie]):.3f}")

# ----------------------------------------------------------------------
# Chainage des phases sur un axe de temps unique (sans doublons)
# ----------------------------------------------------------------------
lignes = []          # (t, phase, idx, P0, a_fixe, a_libre, P_int, P_hertz, r2)
bornes = []          # (t_debut, phase) pour les separateurs
t_debut = 0.0
for k, (ph, serie) in enumerate(phases.items()):
    dt = DT_PHASE.get(ph, DT_DEFAUT)
    bornes.append((t_debut, ph))
    for s in serie:
        if k > 0 and s["idx"] == 0:
            continue          # le fichier 00 = dernier etat de la phase precedente
        lignes.append((t_debut + s["idx"] * dt, ph, s["idx"], s["P0"], s["a_fixe"],
                       s["a_libre"], s["P_int"], s["P_hertz"], s["r2"]))
    t_debut += max(s["idx"] for s in serie) * dt

t = np.array([l[0] for l in lignes])
P0 = np.array([l[3] for l in lignes])
a_libre_t = np.array([l[5] for l in lignes])
P_int = np.array([l[6] for l in lignes])
P_hertz = np.array([l[7] for l in lignes])

with open("P_chaine_vs_t.csv", "w") as f:
    f.write("t,phase,indice,P0_Pa,a_fixe_m,a_libre_m,P_N_par_m_integration,P_N_par_m_hertz,R2\n")
    for l in lignes:
        f.write(",".join(str(v) for v in l) + "\n")
print("\nResultats chaines ecrits dans P_chaine_vs_t.csv")


def separateurs(ax):
    for tb, ph in bornes:
        ax.axvline(tb, color="gray", ls=":", lw=1)
        ax.text(tb, 1.01, ph, transform=ax.get_xaxis_transform(), fontsize=8, va="bottom")


# ----------------------------------------------------------------------
# Graphiques chaines
# ----------------------------------------------------------------------
fig1, ax = plt.subplots(figsize=(10, 5))
ax.plot(t, P_int, "o-", label="P = pi*P0*a/2 (integration)")
ax.plot(t, P_hertz, "x--", label="P = pi*R*P0^2/E* (Hertz)")
separateurs(ax)
ax.set_xlabel("t [s]")
ax.set_ylabel("Charge lineique P = Fn/L [N/m]")
ax.set_title(f"Charge de contact P(t), phases chainees (a = {A_FIXE*1e3:.3f} mm)", pad=18)
ax.grid(alpha=0.3)
ax.legend()
fig1.tight_layout()
fig1.savefig("P_vs_t_chaine.png", dpi=200)

fig2, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
ax1.plot(t, P0 / 1e6, "o-")
ax1.set_ylabel("P0 [MPa]")
ax1.set_title("Pression max de Hertz et demi-largeur de contact, phases chainees", pad=18)
ax2.plot(t, a_libre_t * 1e3, "s", color="lightgray", label="a libre (verification)")
ax2.axhline(A_FIXE * 1e3, color="r", label="a fixe global")
ax2.set_ylabel("a [mm]")
ax2.set_xlabel("t [s]")
for a_ in (ax1, ax2):
    separateurs(a_)
    a_.grid(alpha=0.3)
ax2.legend()
fig2.tight_layout()
fig2.savefig("P0_a_vs_t_chaine.png", dpi=200)

# ----------------------------------------------------------------------
# Figures de controle (mesure vs Hertz)
# ----------------------------------------------------------------------
if CONTROLE_TOUTES_FRAMES:
    demandes = [(ph, s["idx"]) for ph, serie in phases.items() for s in serie]
else:
    demandes = FRAMES_CONTROLE

for ph, idx in demandes:
    cible = [s for s in phases.get(ph, []) if s["idx"] == idx]
    if not cible:
        print(f"[controle] frame {ph}{idx:02d} introuvable ou ignoree")
        continue
    tracer_frame(ph, cible[0])

plt.show()