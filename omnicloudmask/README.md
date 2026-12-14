# Cloud and Shadow Masking for Prodes with OmniCloudMask

<p align="center">
  <img src="https://img.shields.io/badge/License-GPLv3-blue" alt="GPLv3" />
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+" />
  <img src="https://img.shields.io/badge/CUDA-NVIDIA-76B900?logo=nvidia&logoColor=white" alt="CUDA NVIDIA" />
</p>

Mapeamento individual de nuvens e sombras nos mosaicos Sentinel-2 de 16 dias do Brazil Data Cube (`S2-16D-2`) (FERREIRA et al., 2020), com uma adaptação do modelo OmniCloudMask (OCM) (WRIGHT et al., 2025). O OCM foi treinado com cenas de um único dia, enquanto o mosaico reúne, pixel a pixel, observações de datas diferentes. Aplicado direto no mosaico, o modelo pode confundir a mudança de data com névoa e deixar de fora nuvens cortadas pelas emendas. Nesta adaptação, ele indica onde procurar, e o contorno de cada nuvem é definido pela comparação da imagem com a mesma área sem nuvem.

## Resultado

<p align="center">
  <img src="docs/comparacao_metodos.png" width="100%" alt="Mosaico, OCM original e método atual em quatro recortes de 5 × 5 km" />
</p>

<p align="center"><sub>Recortes de 5 × 5 km sobre as imagens de interpretação do Prodes 2026 (R = B11, G = B08, B = B04). O OCM original é o modelo aplicado direto no mosaico, com bandas a 20 m. Em vermelho, os polígonos de nuvem e sombra.</sub></p>

## Instalação

Requer Python 3.10 ou superior e, de preferência, uma GPU NVIDIA com CUDA. Instale primeiro o [PyTorch](https://pytorch.org/get-started/locally/) compatível com a sua versão de CUDA e, em seguida, as demais bibliotecas:

```bash
pip install omnicloudmask rasterio geopandas pyogrio pystac-client scipy scikit-image "shapely>=2.1"
```

Os pesos do modelo são baixados na primeira execução, que precisa de acesso à internet. Sem GPU, o script roda na CPU, mas o processamento é bem mais lento.

## Uso

```bash
python ocm_prodes.py                  # tiles selecionados na planilha de controle
python ocm_prodes.py 021004 002013    # só os tiles informados
```

As datas das imagens são lidas da planilha de controle, que não é alterada. O script pula as cenas que já têm zip na pasta de saída, e uma execução interrompida continua de onde parou. Para refazer uma cena, apague o zip correspondente.

As configurações ficam no início do [`ocm_prodes.py`](ocm_prodes.py) e estão resumidas na tabela abaixo. Os limiares do método vêm logo em seguida no script, em um bloco separado.

| Parâmetro | Descrição |
| --- | --- |
| `TILES` | Tiles da grade BDC_SM_V2 (`hhhvvv`). Se a lista estiver vazia, vale `ORD_RANGE` |
| `ORD_RANGE` | Faixa da coluna "Ord." da aba SITS (`None` = sem limite) |
| `TYPES_TO_RUN` | Cenas primárias (`primary`), secundárias (`secondary`) ou ambas |
| `OUT_DIR` | Pasta de saída (ou variável de ambiente `OCM_OUT_DIR`) |
| `WORKERS` | Tiles processados ao mesmo tempo, cerca de 25 GB de memória para cada um (ou variável `OCM_WORKERS`) |
| `GPU_JOBS` | Tiles que usam a GPU ao mesmo tempo, cerca de 13 GB para cada um |
| `STAC_URL` | Catálogo STAC. O padrão é o servidor interno do BDC; fora do BDC Lab, use `https://data.inpe.br/bdc/stac/v1` |

Em uma GPU H100 (MIG 3g.47gb), com cinco tiles em paralelo, cada cena leva de 4 a 7 minutos. O tempo depende do número de datas que formam o mosaico, pois o modelo é aplicado a cada passagem do satélite. O andamento e a previsão de término aparecem no terminal.

## Metodologia

<p align="center">
  <img src="docs/fluxograma.png" width="100%" alt="Etapas do método: imagens, OmniCloudMask, superfície limpa, nuvem e sombra, mapeamento individual" />
</p>

O método parte do mosaico e das cenas que o formaram, classificados pelo OCM. Em seguida, a imagem é comparada com a superfície limpa, e dessa comparação saem as nuvens e as sombras, mapeadas individualmente. A figura mostra essa sequência, da esquerda para a direita, em um recorte do tile 008005.

### 1. OmniCloudMask

A partir das bandas B04, B03 e B8A, o OCM classifica cada pixel em limpo, nuvem espessa, nuvem fina ou sombra. O modelo é aplicado ao mosaico e às cenas Sentinel-2 L2A que o formaram, localizadas pelas datas da banda `PROVENANCE`. Se houver mais de uma passagem no mesmo dia, cada pixel recebe a classe daquela com valores de B04 e B03 mais próximos do mosaico. Se nenhuma for compatível, vale a classe obtida no próprio mosaico.

Desde a versão de processamento 04.00, as cenas L2A trazem um acréscimo de 1000 na reflectância, que não existe no mosaico. Esse valor é descontado antes da classificação.

### 2. Superfície limpa

A superfície limpa é a referência de como cada pixel aparece sem nuvem: a mediana das observações que a banda SCL indica como limpas nos 415 dias anteriores à imagem. Como a iluminação e a atmosfera variam entre as datas do mosaico, a comparação com essa referência é ajustada para cada data de aquisição, com base nos pixels limpos da vizinhança.

### 3. Nuvem e sombra

Nuvens são mais claras que a superfície limpa na banda B02. Sombras são mais escuras nas bandas B8A e B11 ou, sobre água barrenta, na B04. Nos dois casos, um limiar mais rígido identifica o núcleo, e outro, mais brando, estende o contorno até a borda:

| Classe | Medida | Núcleo | Borda |
| --- | --- | ---: | ---: |
| Nuvem | Aumento da B02 em relação à superfície limpa (reflectância × 10.000) | > 170 | > 100 |
| Sombra | Razão entre a imagem e a superfície limpa | < 0,68 | < 0,80 |

Manchas de névoa transparente maiores que 3 ha e áreas escurecidas sem borda visível maiores que 2 ha são descartadas. No primeiro caso, a superfície continua visível sob a névoa; no segundo, trata-se apenas de menor iluminação. Se houver um núcleo bem escuro e de borda nítida dentro dessas áreas, só ele é mantido como sombra.

### 4. Mapeamento individual

Cada nuvem recebe o seu próprio polígono. Nuvens encostadas são separadas na faixa menos brilhante entre elas, e as sombras são mapeadas à parte. Na limpeza final:

- fragmentos menores que 0,25 ha são unidos ao vizinho com a maior borda em comum; os isolados só são mantidos se forem nuvem espessa;
- áreas limpas de até 1 ha no interior de uma nuvem são preenchidas, e polígonos contidos em outro são incorporados a ele;
- as bordas são simplificadas com tolerância de 10 m, sem criar vãos entre polígonos vizinhos.

## Produto

Os arquivos são gravados em `prodes.amz/data/raw/cloud/`, em duas subpastas criadas pelo script. A pasta `cloud_np/` guarda as máscaras finais, uma por cena, e a `labels/`, os arquivos intermediários.

| Arquivo | Conteúdo |
| --- | --- |
| `cloud_np/rascunho_cloud_<tile>.zip` | Máscara da cena primária |
| `cloud_np/rascunho_cloud_secundaria_<tile>.zip` | Máscara da cena secundária |
| `labels/<tile>_<tipo>_<data>.npz` | Classes do OCM nas cenas de origem, reaproveitadas quando a cena é refeita |

Cada zip contém um shapefile de polígonos em SIRGAS 2000 (EPSG:4674), gerado na resolução de 10 m. O único atributo é o `id`, um número sequencial; o arquivo não distingue nuvem de sombra.

## Referências

FERREIRA, K. R. et al. Earth observation data cubes for Brazil: requirements, methodology and products. **Remote Sensing**, v. 12, n. 24, 4033, 2020. DOI: 10.3390/rs12244033.

WRIGHT, N.; DUNCAN, J. M. A.; CALLOW, J. N.; THOMPSON, S. E.; GEORGE, R. J. Training sensor-agnostic deep learning models for remote sensing: achieving state-of-the-art cloud and cloud shadow identification with OmniCloudMask. **Remote Sensing of Environment**, v. 322, 114694, 2025.

## Licença

Este código é distribuído sob a licença [GNU GPL v3.0](../LICENSE). Ele pode ser usado, modificado e redistribuído, desde que as versões distribuídas mantenham a mesma licença.
