import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd
import shutil


def lire_noeuds_inp(filepath):
    """Extrait dynamiquement les blocs *Node du fichier .inp sans indices fixes."""
    blocs_noeuds = []
    bloc_courant = []
    dans_bloc_node = False

    with open(filepath, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith('**'):
                continue

            if stripped.startswith('*'):
                # Sauvegarde du bloc précédent si on sort d'un bloc *Node
                if dans_bloc_node and bloc_courant:
                    blocs_noeuds.append(np.array(bloc_courant))
                    bloc_courant = []
                # Détection d'une nouvelle section *Node (mais pas *Node output / *Node print)
                dans_bloc_node = stripped.lower().startswith('*node') and not any(
                    kw in stripped.lower() for kw in ('output', 'print', 'file', 'response')
                )
                continue

            if dans_bloc_node:
                valeurs = [float(val.strip()) for val in stripped.split(',') if val.strip()]
                bloc_courant.append(valeurs)

    if dans_bloc_node and bloc_courant:
        blocs_noeuds.append(np.array(bloc_courant))

    return blocs_noeuds


wd = os.getcwd()

# Compte uniquement les dossiers Extracted_files*
dossiers_extracted = [
    d for d in os.listdir(os.path.join(wd, "Extracted_files"))
    if d.startswith("Extracted_files") and os.path.isdir(os.path.join(wd, "Extracted_files", d))
]
nb_iteration = len(dossiers_extracted)

dir_maillage = os.path.join(wd, "Evolution_maillage")
dir_pression = os.path.join(wd, "Profils de pression")

if os.path.exists(dir_maillage):
    shutil.rmtree(dir_maillage)
if os.path.exists(dir_pression):
    shutil.rmtree(dir_pression)

os.makedirs(dir_maillage)
os.makedirs(dir_pression)

for ite in range(nb_iteration + 1):
    if ite == 0:
        inp_path = os.path.join(wd, "Fichiers avant modification", "projet_MIG.inp")
    else:
        inp_path = os.path.join(wd, "Extracted_files", f"Extracted_files{ite}", f"projet_MIG_{ite}.inp")

    blocs = lire_noeuds_inp(inp_path)
    # Bloc 0 : Cylindre (anciennement lignes 20..9355)
    # Bloc 1 : Plan (anciennement lignes 24288..30684)
    coordonnees_cylindre = blocs[0]
    coordonnees_plan = blocs[1]

    keys_plan = coordonnees_plan[:, 0]
    coord_plan_all = coordonnees_plan[:, 1:3]
    keys_cylindre = coordonnees_cylindre[:, 0]
    coord_cylindre_all = coordonnees_cylindre[:, 1:3]

    df_plan = pd.DataFrame(coord_plan_all, columns=['x', 'y'])
    df_plan.index = np.arange(1, len(df_plan) + 1)

    # Ne pas modifier les valeurs de la ligne suivante !!
    df2_plan = df_plan[(df_plan.y >= -0.05) & (df_plan.x <= 0.75) & (df_plan.x >= -0.75)]

    df_cylindre = pd.DataFrame(coord_cylindre_all, columns=['x', 'y'])
    df_cylindre.index = np.arange(1, len(df_cylindre) + 1)
    df2_cylindre = df_cylindre[(df_cylindre.y <= 0.05) & (df_cylindre.x <= 0.75) & (df_cylindre.x >= -0.75)]

    plt.plot(df2_plan.x, df2_plan.y, '.', label='Plan')
    plt.plot(df2_cylindre.x, df2_cylindre.y, '.', label='Cylindre')
    plt.legend()
    plt.title('Usure au niveau des mailles centrales')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.savefig(os.path.join(dir_maillage, f"Usure_iteration_{ite}.png"))
    plt.clf()

ite_arr = np.arange(1, nb_iteration + 1)
pression = []
step = 0.02
nb_points = int(4 / step) + 1
X = np.linspace(-2, 2, nb_points)

for i in ite_arr:
    dat_path = os.path.join(wd, "Extracted_files", f"Extracted_files{i}", "res_pression_plan.dat")
    with open(dat_path, 'r') as fichier:
        all_pressures = [float(val) for line in fichier for val in line.split()]
    pression.append(max(all_pressures))

    plt.clf()
    plt.plot(X, all_pressures, label=f"Itération {i}")
    plt.xlabel('x')
    plt.ylabel('Pression')
    plt.title('Pression')
    plt.legend()
    plt.savefig(os.path.join(dir_pression, f"profil_pression_{i}.png"))

plt.clf()
if nb_iteration >= 1:
    dat_path_1 = os.path.join(wd, "Extracted_files", "Extracted_files1", "res_pression_plan.dat")
    with open(dat_path_1, 'r') as fichier:
        all_pressures = [float(val) for line in fichier for val in line.split()]
    plt.plot(X, all_pressures, label="Itération 1")

for i in range(1, nb_iteration // 10 + 1):
    dat_path_10 = os.path.join(wd, "Extracted_files", f"Extracted_files{i * 10}", "res_pression_plan.dat")
    with open(dat_path_10, 'r') as fichier:
        all_pressures = [float(val) for line in fichier for val in line.split()]
    plt.plot(X, all_pressures, label=f"Itération {i * 10}")

plt.legend()
plt.xlabel('x')
plt.ylabel('Pression')
plt.title('Evolution du profil de pression')
plt.savefig(os.path.join(dir_pression, "pression_evolution.png"))

plt.clf()
plt.plot(ite_arr, pression)
plt.title("Pression maximale en fonction de l'itération")
plt.xlabel('Itération')
plt.ylabel('Pression maximale')
plt.savefig(os.path.join(dir_pression, "pression_max.png"))