# APEX6 Report : rapport expérimental pour les données Bruker APEX6 / SAINT

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25333677.svg)](https://doi.org/10.5281/zenodo.25333677)

*[English version: README.md](README.md)*

Petite application qui lit les fichiers écrits par **Bruker APEX6** après une expérience de diffraction des rayons X sur monocristal et rassemble les valeurs utiles dans **un seul rapport texte** : données du cristal et de la maille, collecte, statistiques d'intégration et de fusion, et un résumé de la qualité.

Elle existe en application prête à l'emploi pour **macOS** et **Windows**, et en script Python.

## Ce que fait le programme

Le programme lit jusqu'à trois fichiers (chacun est facultatif, toutes les combinaisons fonctionnent) :

| Fichier | Écrit par | Ce qui est lu |
|---|---|---|
| `<échantillon>.xml` | APEX6 (export de la base d'échantillons) | formule, cristal, maille avec ses incertitudes, groupe d'espace, runs, Rint, correction d'absorption, statistiques par tranche de résolution |
| `*_0m._ls` | SAINT (dossier `work`) | statistiques d'intégration, complétude, redondance, statistiques de chaque run |
| `*_0m.p4p` | SAINT (dossier `work`) | mosaïcité, et la maille quand aucun fichier XML n'est fourni |

Le rapport contient :

- un **résumé de la qualité**, où chaque indicateur est noté *Excellent*, *Good*, *Fair* ou *Poor*, avec les seuils affichés à côté ;
- les données chimiques et cristallines, la maille et la symétrie, la densité calculée ;
- la collecte : rayonnement, température, nombre de runs et d'images, largeur d'image, temps de pose ;
- les réflexions après mise à l'échelle : Rint, complétude, redondance, I/σ moyen, résolution ;
- la mise à l'échelle et la correction d'absorption (T_min, T_max) ;
- les statistiques d'intégration de SAINT, avec le nombre de taches exclues et la raison ;
- un tableau des runs, où ceux dont le Rsym brut est anormalement élevé sont signalés ;
- les statistiques de fusion par tranche de résolution.

Le rapport est rédigé en anglais. Un rapport complet est donné en exemple : [example_report.txt](example_report.txt).

## Téléchargement

Cliquez sur un nom de fichier pour le télécharger (les fichiers sont dans le dossier [downloads](downloads)) :

| Système | Fichier | Remarques |
|---|---|---|
| **macOS** | [`APEX6_Report.app.zip`](https://github.com/yrousselin/apex6-report/raw/main/downloads/APEX6_Report.app.zip) | pour les Mac à processeur Apple Silicon (M1 et suivants) |
| **Windows** | [`APEX6_Report.exe`](https://github.com/yrousselin/apex6-report/raw/main/downloads/APEX6_Report.exe) | Windows 64 bits |

Il n'y a rien d'autre à installer.

### Premier lancement

Les applications ne sont pas signées : le système demande une confirmation la première fois.

- **macOS :** décompressez le fichier, puis clic droit sur l'application → **Ouvrir** → **Ouvrir**. Si macOS refuse encore, autorisez-la dans **Réglages Système → Confidentialité et sécurité**.
- **Windows :** si le message *« Windows a protégé votre ordinateur »* s'affiche, cliquez sur **Informations complémentaires** → **Exécuter quand même**.

## Utilisation

1. Lancez l'application.
2. Choisissez les fichiers avec les trois boutons **Browse...**. Quand vous choisissez le fichier `._ls`, le fichier `.p4p` voisin est renseigné automatiquement (et inversement).
3. Cliquez sur **Generate report**. Le rapport s'affiche dans la fenêtre, puis le programme demande où l'enregistrer (nom par défaut : `sample.txt`).

## Critères de qualité

| Indicateur | Source | Excellent | Good | Fair |
|---|---|---|---|---|
| Rint (après mise à l'échelle) | XML | ≤ 0,05 | ≤ 0,08 | ≤ 0,12 |
| Complétude (%) | XML et `._ls` | ≥ 99 | ≥ 98 | ≥ 95 |
| I/σ moyen (après mise à l'échelle) | XML | ≥ 20 | ≥ 10 | ≥ 5 |
| I/σ moyen (SAINT) | `._ls` | ≥ 25 | ≥ 15 | ≥ 10 |
| Réflexions sous 2σ (%) | `._ls` | ≤ 10 | ≤ 20 | ≤ 30 |
| Corrélation de forme des taches | `._ls` | ≥ 0,90 | ≥ 0,80 | ≥ 0,70 |
| Mosaïcité (°) | `.p4p` | ≤ 0,40 | ≤ 0,50 | ≤ 0,60 |

Au-delà du seuil *Fair*, la valeur est notée *Poor*. La résolution est aussi comparée au minimum de l'IUCr, sin(θmax)/λ ≥ 0,6 Å⁻¹.

Ces seuils sont **indicatifs** : ce sont des choix faits pour le travail courant sur petites molécules, pas une norme officielle. Pour les modifier, éditez le bloc `CRITERIA` au début du script.

## Utiliser le script Python

Le script n'utilise que la bibliothèque standard de Python (Python 3.8 ou plus récent, avec Tkinter pour la fenêtre).

```
python APEX6_Bruker_Data_report.py
```

Il s'utilise aussi sans la fenêtre :

```
python APEX6_Bruker_Data_report.py --xml sample.xml --ls sample_0m._ls --p4p sample_0m.p4p -o sample.txt
```

## Compiler les applications soi-même

Les applications sont construites avec [PyInstaller](https://pyinstaller.org/), sur le système auquel elles sont destinées.

```
pip install pyinstaller
```

macOS :

```
pyinstaller --windowed --name "APEX6 Report" --icon icons/icone_APEX.icns APEX6_Bruker_Data_report.py
```

Windows :

```
pyinstaller --windowed --onefile --name "APEX6 Report" --icon icons/icone_APEX.ico APEX6_Bruker_Data_report.py
```

Le résultat se trouve dans le dossier `dist`.

## Limites

- Testé avec des fichiers d'APEX6 et de SAINT V8.42, pour un jeu de données au cuivre. D'autres versions peuvent écrire les fichiers différemment : merci de signaler tout problème.
- Le rapport n'existe qu'en anglais.
- Le Rsym brut donné par SAINT est calculé avant la mise à l'échelle et la correction d'absorption. Il est affiché pour information et n'est pas noté ; le critère est le Rint après mise à l'échelle.
- La signification de la seconde valeur de la ligne `MOSAIC` du fichier `.p4p` n'est pas documentée : les deux valeurs sont affichées, seule la première est notée.
- L'application macOS ne fonctionne pas sur les Mac à processeur Intel. Utilisez le script Python, ou compilez l'application sur un tel Mac.


## Comment citer

Si vous utilisez cet outil dans vos travaux, merci de le citer :

> Rousselin, Y. (2026). *APEX6 Report: experimental report for Bruker APEX6 / SAINT data* (version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25333677

Ce DOI renvoie toujours vers la dernière version ; chaque version a aussi son propre DOI sur Zenodo. Le bouton **Cite this repository** de GitHub donne la même référence aux formats APA et BibTeX.

## Crédits

- Le programme lit des fichiers écrits par APEX6, SAINT, SADABS et XPREP (Bruker AXS). C'est un outil indépendant, **sans lien avec Bruker ni approuvé par Bruker**.
- Écrit par Yoann Rousselin avec l'aide de Claude (Anthropic) comme assistant de programmation.

## Licence

MIT. Voir [LICENSE](LICENSE). Vous pouvez utiliser, modifier et partager ce programme librement, à condition de conserver la mention de copyright.

## Auteur

**Yoann Rousselin**, ingénieur de recherche CNRS (cristallographie), ICMUB, Dijon (France).
Questions ou signalement de bugs : ouvrez une *Issue* sur cette page.
