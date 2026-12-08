"""Etapa 2: máscara final, combinando o OmniCloudMask no mosaico com o das cenas originais.

  base  = OCM no mosaico + regra de brilho
  soma  = o que só as cenas originais marcam, se o mosaico mostrar névoa ou sombra naquele pixel
  veto  = nuvem fina/sombra que só o mosaico marca, sem sinal na imagem e com as originais dizendo limpo
  e a mesma limpeza da etapa 1.

Precisa dos rótulos da etapa 1 (comum.SAIDA/rotulos). Saída: comum.SAIDA/cloud_np_combinado/.
Uso: python nuvem_combinado.py [TILE ...]
"""
import sys

import numpy as np
import rasterio

import comum as c

PASTA = c.SAIDA / "cloud_np_combinado"
ROTULOS = c.SAIDA / "rotulos"
HAZE = 250          # névoa: B02 acima do fundo de floresta limpa
SHADOW = 0.75       # sombra: B8A e B11 abaixo desta fração do fundo
PREFETCH = 4


def carregar(tile, date):
    item = c.item_mosaico(tile, date)
    with rasterio.open(item.assets["B04"].href) as s:
        crs, transform, shape = s.crs, s.transform, s.shape
    return item.id, c.ler_mosaico(item, ["B02", "B03", "B04", "B8A", "B11"], shape), crs, transform


def combinar(b, orig):
    valid = b["B04"] > 0
    comp = c.ocm(b["B04"], b["B03"], b["B8A"])
    bright = c.brilho(b) & valid
    f32 = {k: b[k].astype(np.float32) for k in ("B02", "B8A", "B11")}

    s7 = (slice(None, None, 7),) * 2
    clear = (valid & (comp == 0) & (orig == 0))[s7]
    if clear.sum() < 1000:
        haze = shadow = np.zeros_like(valid)
    else:
        bg = {k: np.median(f32[k][s7][clear]) for k in f32}
        haze = f32["B02"] > bg["B02"] + HAZE
        shadow = (f32["B8A"] < SHADOW * bg["B8A"]) & (f32["B11"] < SHADOW * bg["B11"])

    extra = (orig > 0) & (comp == 0) & valid
    aceito = extra & (((orig == 3) & shadow) | ((orig != 3) & haze))
    so_mosaico = (comp > 0) & (orig == 0) & valid
    veto = so_mosaico & (comp != 1) & ~(((comp == 3) & shadow) | ((comp == 2) & haze))

    mask, valid_p = c.limpar((((comp > 0) & ~veto) | bright | aceito) & valid, valid,
                             ((comp == 1) | bright) & valid)
    nv = valid.sum()
    stats = (f"OCM mosaico {(comp > 0).sum() / nv:.1%} | + originais {aceito.sum() / nv:.1%}"
             f" | vetado {veto.sum() / nv:.1%} | final {mask.sum() / valid_p.sum():.1%}")
    return mask, stats


def processar(tile, kind, date, dados):
    rotulo = ROTULOS / f"{tile}_{kind}_{date}.npz"
    if not rotulo.exists():
        raise FileNotFoundError(f"rode antes a etapa 1 (falta {rotulo.name})")
    scene_id, b, crs, transform = dados
    mask, stats = combinar(b, np.load(rotulo)["pred"])
    zip_path = c.zip_de(PASTA, tile, kind)
    n = c.salvar_zip(mask, transform, crs, zip_path)
    return f"{scene_id} | {stats} | {n} polígonos -> {zip_path.name}"


if __name__ == "__main__":
    sys.exit(c.executar(PASTA, carregar, processar, PREFETCH))
