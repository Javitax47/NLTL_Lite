"""Registro de experimentos disponibles."""
from experiments import (
    B1_soliton, B2_horizonte, B4_BHL,
    S1_schwarzschild, S3_orbitas, K1_kerr,
    K2_kerr_genuine, K3_ergosphere, K4_slingshot, K5_penrose,
)

REGISTRY = {
    "B1": B1_soliton.B1_Soliton,
    "B2": B2_horizonte.B2_Horizonte,
    "B4": B4_BHL.B4_BHL,
    "S1": S1_schwarzschild.S1_Schwarzschild,
    "S3": S3_orbitas.S3_Orbitas,
    "K1": K1_kerr.K1_Kerr,
    # K2-K5: bias rotante via mezzanine enchufable (J_MEZZ, J_STAT sin shunts)
    "K2": K2_kerr_genuine.K2_KerrGenuine,
    "K3": K3_ergosphere.K3_Ergosphere,
    "K4": K4_slingshot.K4_Slingshot,
    "K5": K5_penrose.K5_Penrose,
}


def get(exp_id: str):
    if exp_id not in REGISTRY:
        raise KeyError(f"Experimento '{exp_id}' no registrado")
    return REGISTRY[exp_id]


def list_all():
    return [
        {"id": k, "name": v.NAME, "description": v.DESCRIPTION}
        for k, v in REGISTRY.items()
    ]
