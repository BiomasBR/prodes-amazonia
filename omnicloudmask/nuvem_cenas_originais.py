"""Etapa 1: OmniCloudMask nas cenas Sentinel-2 originais (um dia só) em vez do mosaico de 16 dias.

Para cada pixel do mosaico S2-16D-2, a banda PROVENANCE diz de que dia ele veio. O modelo roda nas
cenas S2_L2A-1 daquele dia e cada pixel recebe a resposta da passagem que tem os mesmos valores do
mosaico. Depois: regra de brilho e limpeza.

Saídas (em comum.SAIDA): cloud_np_originais/ (zips) e rotulos/ (classe do OCM por pixel, usada na etapa 2).
Uso: python nuvem_cenas_originais.py [TILE ...]
"""
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import numpy as np
import rasterio

import comum as c

PASTA = c.SAIDA / "cloud_np_originais"
ROTULOS = c.SAIDA / "rotulos"
BANDAS = ["B04", "B03", "B8A"]
MATCH_MAX = 100     # diferença máxima (B04 + B03) para dizer que o pixel veio daquela passagem
PREFETCH = 3


def carregar(tile, date):
    item = c.item_mosaico(tile, date)
    with rasterio.open(item.assets["PROVENANCE"].href) as s:
        prov, crs, transform, shape = s.read(1), s.crs, s.transform, s.shape
    comp = c.ler_mosaico(item, ["B02", "B03", "B04", "B8A", "B11"], shape)

    passagens = []
    with ThreadPoolExecutor(12) as pool:
        for day in np.unique(prov[prov > 0]):
            d = (datetime(int(date[:4]), 1, 1) + timedelta(days=int(day) - 1)).strftime("%Y-%m-%d")
            itens = list(c.cat.search(collections=[c.CENAS], bbox=item.bbox, datetime=f"{d}/{d}").items())
            # no mesmo dia pode haver mais de um satélite/órbita passando sobre o tile
            grupos = {}
            for it in sorted(itens, key=lambda i: i.id):
                grupos.setdefault(it.id[:26] + it.id.split("_")[4], []).append(it)
            for its in grupos.values():
                res = list(pool.map(lambda j: c.ler_na_grade(j[0].assets[j[1]].href, crs, transform, shape,
                                                             c.l2a_offset(j[0])),
                                    [(it, b) for it in its for b in BANDAS]))
                stack = np.zeros((3,) + shape, np.uint16)
                for i in range(len(its)):
                    vazio = stack[0] == 0
                    for k in range(3):
                        stack[k][vazio] = res[3 * i + k][vazio]
                del res
                if ((prov == day) & (stack[0] > 0)).any():
                    passagens.append((day, stack))
    return item.id, prov, comp, passagens, crs, transform


def processar(tile, kind, date, dados):
    scene_id, prov, comp, passagens, crs, transform = dados
    valid = comp["B04"] != 0
    pred = np.zeros(prov.shape, np.uint8)
    best = np.full(prov.shape, np.inf, np.float32)
    c04, c03 = comp["B04"].astype(np.float32), comp["B03"].astype(np.float32)
    for day, stack in passagens:
        diff = np.abs(stack[0] - c04) + np.abs(stack[1] - c03)
        win = (prov == day) & (stack[0] > 0) & (diff < best)
        if win.any():
            p = c.ocm(*stack)
            pred[win] = p[win]
            best[win] = diff[win]
            del p
        del diff
    falta = valid & (best > MATCH_MAX)           # sem cena original correspondente: OCM no mosaico
    if falta.any():
        p = c.ocm(comp["B04"], comp["B03"], comp["B8A"])
        pred[falta] = p[falta]
    pred[~valid] = 0

    bright = c.brilho(comp) & valid
    mask, valid_p = c.limpar((pred > 0) | bright, valid, ((pred == 1) | bright) & valid)

    ROTULOS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(ROTULOS / f"{tile}_{kind}_{date}.npz", pred=pred)
    zip_path = c.zip_de(PASTA, tile, kind)
    n = c.salvar_zip(mask, transform, crs, zip_path)
    nv = valid.sum()
    return (f"{scene_id} | {len(passagens)} passagens | OCM originais {(pred > 0).sum() / nv:.1%}"
            f" | brilho +{(bright & (pred == 0)).sum() / nv:.1%} | sem cena original {falta.sum() / nv:.2%}"
            f" | final {mask.sum() / valid_p.sum():.1%} | {n} polígonos -> {zip_path.name}")


if __name__ == "__main__":
    sys.exit(c.executar(PASTA, carregar, processar, PREFETCH))
