# Cloud and Shadow Masking for Prodes with OmniCloudMask

<p align="center">
  <img src="https://img.shields.io/badge/License-GPLv3-blue" alt="GPLv3" />
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+" />
  <img src="https://img.shields.io/badge/CUDA-NVIDIA-76B900?logo=nvidia&logoColor=white" alt="CUDA NVIDIA" />
</p>

Máscara de nuvem e sombra de nuvem para as imagens do Prodes, feita sobre os mosaicos Sentinel-2 de 16 dias do Brazil Data Cube (`S2-16D-2`) (FERREIRA et al., 2020) com o modelo OmniCloudMask (WRIGHT et al., 2025). O produto é um shapefile compactado por cena, primária e secundária de cada tile, no mesmo formato da pasta `cloud_np`.

O OmniCloudMask foi treinado com cenas de um único dia, e o mosaico do BDC junta, em cada pixel, a observação menos nublada de 16 dias. Nas emendas entre datas e nos véus de névoa, o modelo erra mais. Por isso ele roda duas vezes, no mosaico e nas cenas Sentinel-2 L2A de cada dia que formou o mosaico, e as duas respostas são conferidas com o próprio mosaico antes de entrar na máscara.

## Exemplos

Recortes de 5 × 5 km em quatro tiles, sobre as imagens de interpretação do Prodes 2026 (composição R = B11, G = B08, B = B04, com o contraste usado na interpretação), com a máscara de nuvem e sombra em vermelho. As colunas são:

| Coluna | Método |
| --- | --- |
| Mosaico BDC 16D | Imagem de interpretação do Prodes, sem máscara |
| OCM original | OmniCloudMask (OCM) direto no mosaico, com bandas a 20 m (`mapping_cloud.py`) |
| OCM + regras | OCM a 10 m com regras de névoa, sombra, datas vizinhas e costura (`new_cloud.py`, pasta `cloud_np`) |
| OCM S2 L2A | OCM nas cenas Sentinel-2 L2A de cada dia do mosaico (etapa 1) |
| OCM 16D + S2 L2A | Combinação do OCM no mosaico com o OCM nas cenas L2A (etapa 2, máscara final) |

<p align="center">
  <img src="docs/comparacao_metodos.png" width="100%" alt="Comparação entre métodos de máscara de nuvem em quatro tiles" />
</p>

No tile 008005, o método com regras mascarou 76% do recorte, quase tudo floresta limpa: são blocos que vieram de outra data do mosaico, com um tom de verde um pouco diferente, e que a regra de costura marcou inteiros. No 007005, o OCM original e o método com regras cobrem grandes áreas de floresta sem nuvem. No 007003 e no 005010, a máscara das cenas originais avança sobre a floresta em volta das nuvens daquele dia e chega a 70% e 62% do recorte. Em todos os casos, o combinado fica só com as nuvens e as sombras visíveis no mosaico.

Em área total, a máscara combinada fica próxima à do método com regras (diferença de 0 a 1,4 ponto percentual nas cenas comparadas). A diferença está na posição dos polígonos, com menos floresta limpa mascarada.

## 1. Instalação

Requer Python 3.10 ou superior e, de preferência, uma GPU NVIDIA com CUDA. Instale o [PyTorch](https://pytorch.org/get-started/locally/) para a sua versão de CUDA e depois:

```bash
pip install omnicloudmask rasterio geopandas pyogrio pystac-client scipy
```

Os pesos do modelo são baixados pelo pacote `omnicloudmask` na primeira execução.

## 2. Uso

São dois scripts, rodados em sequência. A etapa 2 usa os rótulos gravados pela etapa 1.

```bash
python ocm_source_scenes.py     # etapa 1: OmniCloudMask nas cenas originais
python ocm_combined.py          # etapa 2: máscara final
```

Sem argumentos, os scripts processam os tiles selecionados pela coluna "Ord." da aba SITS da planilha de controle. Para rodar só alguns tiles, basta passar os códigos: `python ocm_combined.py 021004 002013`. A planilha é apenas lida. Cenas que já têm zip na pasta de saída são puladas, então uma execução interrompida continua de onde parou.

Os parâmetros ficam no início do [`ocm_prodes.py`](ocm_prodes.py):

| Parâmetro | Descrição |
| --- | --- |
| `TILES` | Lista de tiles da grade BDC_SM_V2 (`hhhvvv`). Vazia, usa `ORD_RANGE` |
| `ORD_RANGE` | Faixa de valores da coluna "Ord." da aba SITS (`None` = sem limite) |
| `TYPES_TO_RUN` | Cenas a processar: `primary`, `secondary` ou ambas |
| `SHEET_ID`, `TABS`, `COLUMNS` | Planilha, abas e colunas de onde vêm as datas das imagens |
| `OUT_DIR` | Pasta de saída; também pode ser definida pela variável de ambiente `OCM_OUT_DIR` |
| `STAC_URL` | STAC do BDC. O padrão é o servidor interno, mais rápido dentro do BDC Lab; fora dele, use `https://data.inpe.br/bdc/stac/v1` |
| `CLOSE_M`, `MIN_HOLE_HA`, `MIN_POLY_HA`, `SIMPLIFY_M` | Parâmetros da limpeza (ver 3.5) |

Os limiares de névoa e sombra da etapa 2 (`HAZE`, `SHADOW`) ficam no [`ocm_combined.py`](ocm_combined.py).

## 3. Metodologia

<p align="center">
  <img src="docs/fluxograma.png" width="100%" alt="Fluxograma das duas etapas" />
</p>

### 3.1 Dados de entrada

Do mosaico `S2-16D-2` são lidas as bandas B02, B03, B04, B8A e B11, na grade de 10 m do tile (10.560 × 10.560 pixels), e a banda `PROVENANCE`, que guarda o dia do ano de onde veio cada pixel. As cenas de um único dia vêm da coleção `S2_L2A-1` do mesmo STAC e são reprojetadas para a grade do mosaico.

### 3.2 OmniCloudMask

O OmniCloudMask é uma rede de segmentação que classifica cada pixel em limpo (0), nuvem espessa (1), nuvem fina (2) ou sombra de nuvem (3), a partir das bandas do vermelho, do verde e do infravermelho próximo (WRIGHT et al., 2025). Aqui são usadas a B04, a B03 e a B8A, na versão 4 do modelo. A imagem é processada em blocos de 1000 × 1000 pixels com sobreposição de 300, em lotes de 32 blocos, e a montagem dos blocos também é feita na GPU.

### 3.3 Etapa 1: cenas originais

Para cada dia presente na `PROVENANCE`, o script busca as cenas L2A daquele dia que cobrem o tile e roda o modelo em cada passagem. Dois detalhes foram necessários para que as cenas batessem com o mosaico:

- A partir da versão de processamento 04.00 da ESA (`N0400` no nome da cena), o L2A guarda a reflectância somada a 1000, e o mosaico do BDC não. Esse valor é descontado antes do modelo.
- Em alguns tiles, dois satélites ou duas órbitas passam no mesmo dia, e a `PROVENANCE` não diz qual delas foi usada. Cada pixel fica com o rótulo da passagem cujos valores de B04 e B03 mais se aproximam do mosaico. Quando nenhuma passagem fica a menos de 100 de diferença, vale a resposta do modelo rodado no próprio mosaico.

O resultado é um rótulo de 0 a 3 por pixel, gravado em `labels/`. A etapa 1 também grava uma máscara só com esses rótulos, em `cloud_np_source/`, usada para comparação.

Sozinha, essa máscara tem um problema: os pixels que o BDC aproveitou de um dia nublado ficam colados nas nuvens daquele dia, e o modelo tende a marcar uma faixa larga em volta delas. Na figura de exemplos, é o que acontece nos tiles 007003 e 005010.

### 3.4 Etapa 2: combinação

A etapa 2 roda o modelo no mosaico e cruza a resposta com os rótulos da etapa 1. O fundo de referência é a mediana de B02, B8A e B11 nos pixels que as duas versões consideram limpos.

1. A base é o que o modelo marca no mosaico, mais uma regra de brilho para núcleos de nuvem muito claros (B02 e B04 acima de 2500 e B02 acima de 0,8 × B11).
2. Um pixel marcado só pelas cenas originais entra na máscara se o mosaico mostrar sinal dele: névoa quando a B02 passa de fundo + 250, sombra quando a B8A e a B11 ficam abaixo de 75% do fundo.
3. Nuvem fina ou sombra marcada só no mosaico sai da máscara quando as cenas originais dizem que o pixel está limpo e a imagem não mostra névoa nem escurecimento. Nuvem espessa nunca é retirada.

### 3.5 Limpeza

A máscara de 10 m passa para uma grade de 20 m, em que um pixel de 20 m é marcado se qualquer um dos quatro pixels de 10 m estiver marcado. Depois, os vãos de até 20 m entre nuvens são fechados, os buracos menores que 1 ha são preenchidos e as manchas isoladas menores que 0,25 ha são removidas, a não ser que contenham nuvem espessa. Os polígonos são simplificados com tolerância de 10 m.

### 3.6 Execução

Enquanto a GPU processa uma cena, as próximas já estão sendo baixadas em paralelo. Numa H100 MIG 3g.47gb, com o servidor interno do BDC, a etapa 1 leva cerca de 65 s por cena (37 a 90 s, conforme o número de passagens) e a etapa 2, de 20 a 30 s. Na etapa 1, a maior parte do tempo vai na leitura e reprojeção das cenas L2A: em média cinco passagens por cena, cada uma com seis a oito recortes.

## 4. Produto

| Item | Valor |
| --- | --- |
| Arquivo | `OUT_DIR/cloud_np_combined/rascunho_cloud_<tile>.zip` (primária) e `rascunho_cloud_secundaria_<tile>.zip` (secundária) |
| Conteúdo | Shapefile de polígonos de nuvem e sombra, sem distinção de classe |
| Atributos | `id` (inteiro sequencial) |
| Sistema de referência | SIRGAS 2000, EPSG:4674 |
| Resolução da máscara | 20 m |
| Intermediários | `OUT_DIR/labels/<tile>_<tipo>_<data>.npz` (rótulos da etapa 1) e `OUT_DIR/cloud_np_source/` |

## 5. Métodos testados

Antes do método combinado, foram usados ou testados:

- OmniCloudMask direto no mosaico, com bandas a 20 m (`mapping_cloud.py`). Marca bem o centro das nuvens, mas deixa passar névoa, bordas e sombras.
- Método com regras (`new_cloud.py`), usado na `cloud_np`: OmniCloudMask a 10 m mais regras de névoa, sombra, comparação com mosaicos vizinhos e costura por data da `PROVENANCE`. Pega muito mais nuvem, mas a regra de costura mascarou blocos de floresta limpa em vários tiles.
- Banda SCL do Sentinel-2. O BDC já usa a SCL para montar o mosaico, então as nuvens que sobram são justamente as que ela não detectou. Em seis cenas, de 68% a 98% do que a SCL marcava já estava na máscara, e o restante era floresta limpa.
- Limiar sobre a probabilidade do modelo e faixa de segurança em volta das nuvens. Nenhum dos dois melhorou o resultado; a faixa engrossava demais a máscara.

Depois do método combinado, três ajustes foram testados e não adotados, porque o ganho foi pequeno ou negativo:

- Aceitar a passagem do dia mesmo quando ela difere do mosaico em mais de 100. Nas cenas com mais pixels nessa situação (19% a 28% do tile), a diferença vem de uma variação radiométrica de um dia inteiro entre o L2A e o mosaico, e a máscara final mudou em no máximo 0,5% dos pixels.
- Vetar também a nuvem espessa marcada só no mosaico, quando as cenas originais dizem limpo e não há sinal de névoa. Saíram de 0,06% a 1,1% da máscara, mas sobretudo bordas de nuvens reais.
- Modelos do CloudSEN12 (AYBAR et al., 2022), UNetMobV2 e SEnSeIv2, como segunda opinião. Treinados em L1C com 13 bandas, eles acrescentaram no máximo 1,9% ao combinado e deixaram de fora nuvens evidentes no mosaico L2A.

## 6. Limitações

- Ainda não há avaliação quantitativa. As comparações foram feitas visualmente, e o próximo passo é uma amostra de pontos interpretados para medir omissão e inclusão.
- Faixas de névoa fina que cobrem uma data inteira do mosaico podem ficar de fora, quando nem o OCM no mosaico a 10 m nem o OCM nas cenas originais as marcam (por exemplo, tiles 005009 e 006011). O método com regras pegava parte delas com a regra de costura, ao custo dos blocos de floresta limpa.
- Os rótulos da etapa 1 podem servir para ajuste fino (fine-tuning) do modelo com dados do BDC, desde que antes se retire deles a faixa marcada em excesso em volta das nuvens.

## Referências

AYBAR, C. et al. CloudSEN12, a global dataset for semantic understanding of cloud and cloud shadow in Sentinel-2. **Scientific Data**, v. 9, 782, 2022. DOI: 10.1038/s41597-022-01878-2.

FERREIRA, K. R. et al. Earth observation data cubes for Brazil: requirements, methodology and products. **Remote Sensing**, v. 12, n. 24, 4033, 2020. DOI: 10.3390/rs12244033.

WRIGHT, N.; DUNCAN, J. M. A.; CALLOW, J. N.; THOMPSON, S. E.; GEORGE, R. J. Training sensor-agnostic deep learning models for remote sensing: achieving state-of-the-art cloud and cloud shadow identification with OmniCloudMask. **Remote Sensing of Environment**, v. 322, 114694, 2025.

## Licença

Distribuído sob a licença [GNU GPL v3.0](../LICENSE).
