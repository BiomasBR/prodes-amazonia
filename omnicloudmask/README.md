# Cloud and Shadow Masking for Prodes with OmniCloudMask

<p align="center">
  <img src="https://img.shields.io/badge/License-GPLv3-blue" alt="GPLv3" />
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+" />
  <img src="https://img.shields.io/badge/CUDA-NVIDIA-76B900?logo=nvidia&logoColor=white" alt="CUDA NVIDIA" />
</p>

Máscara de nuvem e sombra de nuvem para as imagens do Prodes, com um polígono por nuvem. As imagens são os mosaicos Sentinel-2 de 16 dias do Brazil Data Cube (`S2-16D-2`) (FERREIRA et al., 2020), e a detecção parte do modelo OmniCloudMask (OCM) (WRIGHT et al., 2025).

O OCM foi treinado com cenas de um único dia, enquanto o mosaico reúne, pixel a pixel, observações de datas diferentes. Aplicado direto no mosaico, ele confunde a mudança de data com névoa e deixa passar nuvens cortadas pelas emendas. Aqui, o modelo indica onde procurar, e o contorno de cada nuvem sai da comparação da imagem com a mesma área sem nuvem.

## Resultado

<p align="center">
  <img src="docs/comparacao_metodos.png" width="100%" alt="Mosaico, OCM original e método atual em quatro recortes de 5 × 5 km" />
</p>

<p align="center"><sub>Recortes de 5 × 5 km sobre as imagens de interpretação do Prodes 2026 (R = B11, G = B08, B = B04). O OCM original é o modelo aplicado direto no mosaico, com bandas a 20 m. As linhas vermelhas são os limites dos polígonos.</sub></p>

| Tile | OCM original | Método atual | O que muda |
| --- | ---: | ---: | --- |
| 008005 | 98,7% | 15,0% | A floresta limpa sai da máscara, e nuvens e sombras ficam em polígonos próprios |
| 002012 | 6,9% | 15,7% | Entram as nuvens cortadas pelas emendas do mosaico |
| 011010 | 6,4% | 14,3% | Entram os restos de nuvem em volta das áreas trocadas por outra data |
| 002011 | 42,5% | 13,2% | Fica o centro da nuvem fina; a névoa transparente em volta, que deixa ver a floresta, sai |

Os valores são a parte do recorte coberta pela máscara. Os recortes foram escolhidos em locais onde os dois métodos discordam; em nuvens isoladas sobre floresta, os resultados são parecidos.

## Instalação

Requer Python 3.10 ou superior e, de preferência, uma GPU NVIDIA com CUDA. Instale o [PyTorch](https://pytorch.org/get-started/locally/) para a sua versão de CUDA e depois:

```bash
pip install omnicloudmask rasterio geopandas pyogrio pystac-client scipy scikit-image "shapely>=2.1"
```

Os pesos do modelo são baixados na primeira execução.

## Uso

```bash
python ocm_prodes.py                  # tiles selecionados na planilha de controle
python ocm_prodes.py 021004 002013    # só os tiles informados
```

As datas das imagens vêm da planilha de controle, que é apenas lida. Cenas que já têm zip na pasta de saída são puladas, e por isso uma execução interrompida continua de onde parou. Para refazer uma cena, apague o zip dela.

As configurações ficam no início do [`ocm_prodes.py`](ocm_prodes.py):

| Parâmetro | Descrição |
| --- | --- |
| `TILES` | Tiles da grade BDC_SM_V2 (`hhhvvv`). Se vazio, vale `ORD_RANGE` |
| `ORD_RANGE` | Faixa da coluna "Ord." da aba SITS (`None` = sem limite) |
| `TYPES_TO_RUN` | Cenas primárias (`primary`), secundárias (`secondary`) ou ambas |
| `OUT_DIR` | Pasta de saída. Também aceita a variável de ambiente `OCM_OUT_DIR` |
| `WORKERS` | Tiles processados ao mesmo tempo, com cerca de 25 GB de memória cada. Também aceita `OCM_WORKERS` |
| `GPU_JOBS` | Quantos deles usam a GPU ao mesmo tempo, com cerca de 13 GB cada |
| `STAC_URL` | Servidor interno do BDC. Fora do BDC Lab, use `https://data.inpe.br/bdc/stac/v1` |

Com a configuração padrão, numa H100 MIG 3g.47gb, cada cena leva de 4 a 7 minutos, com cinco tiles em paralelo.

## Metodologia

<p align="center">
  <img src="docs/fluxograma.png" width="100%" alt="Fluxograma do método" />
</p>

### 1. Onde há nuvem

O OCM classifica cada pixel em limpo, nuvem espessa, nuvem fina ou sombra a partir das bandas B04, B03 e B8A. Ele roda no mosaico e também nas cenas Sentinel-2 L2A dos dias que o formaram, identificados pela banda `PROVENANCE`. Quando há mais de uma passagem no mesmo dia, cada pixel recebe a classe da passagem com os valores de B04 e B03 mais próximos do mosaico. Se nenhuma for compatível, vale a classe do próprio mosaico.

A partir da versão de processamento 04.00, as cenas L2A guardam a reflectância somada a 1000, e o mosaico não. Esse valor é descontado antes da comparação.

### 2. Superfície limpa

A referência de cada pixel é a mediana das observações sem nuvem dos 415 dias anteriores à imagem, segundo a banda SCL. Como cada data do mosaico tem luz e atmosfera próprias, a diferença entre a imagem e a referência é ajustada separadamente por data de aquisição, com base nos pixels limpos da vizinhança.

### 3. Nuvem e sombra

A nuvem é o que está mais claro na B02 do que a superfície limpa. A sombra é o que está mais escuro na B8A e na B11 ou, em água barrenta, na B04. Nos dois casos, um limiar mais rígido localiza o núcleo e outro, mais brando, leva o contorno até a borda:

| Classe | Medida | Núcleo | Borda |
| --- | --- | ---: | ---: |
| Nuvem | B02 acima da superfície limpa (reflectância × 10.000) | 170 | 100 |
| Sombra | Fração do brilho da superfície limpa | 0,68 | 0,80 |

Névoa transparente com mais de 3 ha e escurecimentos sem borda visível com mais de 2 ha são descartados.

### 4. Um polígono por nuvem

Nuvens encostadas são separadas no vale de brilho entre elas, qualquer que seja o tamanho, e as sombras formam polígonos à parte. Depois:

- pedaços menores que 0,25 ha se juntam ao vizinho com a maior borda em comum; os isolados só ficam se forem nuvem espessa;
- áreas limpas de até 1 ha dentro de uma nuvem são preenchidas, e nenhum polígono fica dentro de outro;
- as bordas são simplificadas em 10 m, sem abrir frestas entre polígonos vizinhos.

## Produto

Os arquivos são gravados em `prodes.amz/data/raw/cloud/`:

| Arquivo | Conteúdo |
| --- | --- |
| `cloud_np/rascunho_cloud_<tile>.zip` | Máscara da cena primária |
| `cloud_np/rascunho_cloud_secundaria_<tile>.zip` | Máscara da cena secundária |
| `labels/<tile>_<tipo>_<data>.npz` | Classes do OCM nas cenas de origem, reaproveitadas se a cena for refeita |

Cada zip traz um shapefile de polígonos em SIRGAS 2000 (EPSG:4674), feito a partir de uma máscara de 10 m. O único atributo é o `id`, sequencial, sem distinção entre nuvem e sombra.

## Limitações

- A avaliação até aqui foi visual. Falta medir omissão e inclusão com uma amostra de pontos interpretados.
- Nuvem fina sobre água barrenta muito clara pode ficar de fora em parte, como no estuário do tile 027005.
- Trechos muito escuros vindos de outra data do mosaico podem ser marcados como sombra, como no tile 013010.

## Referências

FERREIRA, K. R. et al. Earth observation data cubes for Brazil: requirements, methodology and products. **Remote Sensing**, v. 12, n. 24, 4033, 2020. DOI: 10.3390/rs12244033.

WRIGHT, N.; DUNCAN, J. M. A.; CALLOW, J. N.; THOMPSON, S. E.; GEORGE, R. J. Training sensor-agnostic deep learning models for remote sensing: achieving state-of-the-art cloud and cloud shadow identification with OmniCloudMask. **Remote Sensing of Environment**, v. 322, 114694, 2025.

## Licença

Distribuído sob a licença [GNU GPL v3.0](../LICENSE).
