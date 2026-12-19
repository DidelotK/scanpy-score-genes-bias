"""Importe torch AVANT pyarrow. A importer en tout premier.

Probleme constate sur cette machine (Windows 11, torch 2.11.0+cu128,
pyarrow 18.1.0), reproductible et non intermittent :

    python -c "import pyarrow; import torch"
    -> OSError: [WinError 1114] Une routine d'initialisation d'une
       bibliotheque de liens dynamiques (DLL) a echoue.
       Error loading "...\\torch\\lib\\c10.dll"

    python -c "import torch; import pyarrow"   -> OK

Les deux paquets embarquent des DLL runtime incompatibles ; celui charge en
second ne peut plus initialiser les siennes. `import pandas` declenche le
meme echec parce que pandas importe pyarrow, et `import scanpy` / `anndata`
parce qu'ils importent pandas.

Ce module se contente d'importer torch le premier. Il ne leve jamais : si
torch est absent ou cassE, `torch` vaut None et les backends GPU sont
simplement indisponibles, l'analyse CPU restant intacte.

Diagnostic complet et contournements dans README.md, section
"Piege d'environnement".
"""
from __future__ import annotations

try:
    import torch  # noqa: F401  (importe pour son effet de bord d'ordre)
except Exception:  # noqa: BLE001 - toute defaillance doit rester non fatale
    torch = None  # type: ignore[assignment]

__all__ = ["torch"]
