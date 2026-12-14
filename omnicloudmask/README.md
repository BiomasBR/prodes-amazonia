# Cloud and Shadow Masking for Prodes with OmniCloudMask

<p align="center">
  <img src="https://img.shields.io/badge/License-GPLv3-blue" alt="GPLv3" />
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+" />
  <img src="https://img.shields.io/badge/CUDA-NVIDIA-76B900?logo=nvidia&logoColor=white" alt="CUDA NVIDIA" />
</p>

Mapeamento individual de nuvens e sombras nos mosaicos Sentinel-2 de 16 dias do Brazil Data Cube (`S2-16D-2`) (FERREIRA et al., 2020), em adaptação ao modelo OmniCloudMask (OCM) (WRIGHT et al., 2025). O OCM foi treinado com cenas de um único dia, enquanto o mosaico reúne, pixel a pixel, observações de datas diferentes. Aplicado direto no mosaico, o modelo pode confundir a mudança de data com névoa e deixar de fora nuvens cortadas pelas emendas. Enquanto que no método atual, a classificação indica a localização de nuvens e sombras, e os contornos são definidos pela comparação da imagem com a mesma área sem nuvem.

## Resultado

<p align="center">
  <img src="docs/comparacao_metodos.png" width="100%" alt="Mosaico, OCM original e método atual em quatro recortes de 5 × 5 km" />
</p>

<p align="center"><sub>Recortes de 5 × 5 km sobre as imagens de interpretação do Prodes 2026 (R = B11, G = B08, B = B04). O OCM original é o modelo aplicado direto no mosaico, com bandas a 20 metros. Em vermelho, os polígonos de nuvem e sombra.</sub></p>

## Instalação

Requer Python 3.10 ou superior e, de preferência, uma GPU NVIDIA com CUDA. É necessário instalar primeiro o [PyTorch](https://pytorch.org/get-started/locally/) compatível com a versão de CUDA disponível e, em seguida, as demais bibliotecas:

```bash
pip install omnicloudmask rasterio geopandas pyogrio pystac-client scipy scikit-image "shapely>=2.1"
```

Os pesos do modelo são baixados na primeira execução, que precisa de acesso à internet. Sem GPU, o script roda na CPU, mas o processamento é bem mais lento.

## Uso

```bash
python ocm_prodes.py                  # tiles selecionados na planilha de controle
python ocm_prodes.py 021004 002013    # só os tiles informados
```

As datas das imagens são lidas da planilha de controle, que não é alterada. O script pula as cenas que já têm zip na pasta de saída, e uma execução interrompida continua de onde parou. Para refazer uma cena, basta apagar o zip correspondente.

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

Em uma GPU H100 (MIG 3g.47gb), com cinco tiles em paralelo, cada cena leva de 4 a 7 minutos. O tempo depende do número de datas que formam o mosaico, pois a classificação é aplicada a cada passagem do satélite. O andamento e a previsão de término aparecem no terminal.

## Metodologia

<p align="center">
  <img src="docs/etapas_metodo.png" width="100%" alt="Etapas do método, de a) a e), em um recorte do tile 008005" />
</p>

<p align="center"><sub>Etapas do método em um recorte do tile 008005. As letras correspondem às subseções a seguir.</sub></p>

### a) Imagens de entrada

São utilizados o mosaico `S2-16D-2` e as cenas Sentinel-2 L2A que o formaram, identificadas pelas datas da banda `PROVENANCE`. Desde a versão de processamento 04.00, as cenas L2A apresentam um acréscimo de 1000 na reflectância, inexistente no mosaico, que é descontado antes da classificação.

### b) Classificação com o OmniCloudMask

A partir das bandas B04, B03 e B8A, o OCM classifica cada pixel como limpo, nuvem espessa, nuvem fina ou sombra. A classificação é aplicada ao mosaico e a cada cena de origem. Em datas com mais de uma passagem do satélite, adota-se a classe da passagem cujos valores de B04 e B03 mais se aproximam dos valores do mosaico. Na ausência de passagem compatível, adota-se a classe obtida no próprio mosaico.

### c) Superfície limpa

A superfície limpa corresponde à mediana das observações sem nuvem, segundo a banda SCL, nos 415 dias anteriores à imagem. Como a iluminação e a atmosfera variam entre as datas que compõem o mosaico, a diferença entre a imagem e essa referência é ajustada por data de aquisição, com base nos pixels limpos da vizinhança.

### d) Detecção de nuvem e sombra

Nuvens são detectadas pelo aumento da reflectância na banda B02 em relação à superfície limpa. Sombras são detectadas pela redução nas bandas B8A e B11 ou, sobre água barrenta, na B04. Em ambos os casos, aplica-se um limiar mais restritivo para identificar o núcleo e outro, menos restritivo, para delimitar a borda.

| Classe | Medida | Núcleo | Borda |
| --- | --- | ---: | ---: |
| Nuvem | Aumento da B02 em relação à superfície limpa (reflectância × 10.000) | > 170 | > 100 |
| Sombra | Razão entre a imagem e a superfície limpa | < 0,68 | < 0,80 |

Manchas de névoa transparente maiores que 3 ha são descartadas, pois a superfície permanece visível. Também são descartadas as áreas escurecidas maiores que 2 ha sem borda definida, associadas à menor iluminação, com exceção de núcleos escuros de borda nítida, mantidos como sombra.

### e) Mapeamento individual

Cada nuvem é representada por um polígono próprio. Nuvens adjacentes são separadas na faixa de menor brilho entre os núcleos, e as sombras são mapeadas em polígonos distintos. O resultado passa por três operações de limpeza:

- união de fragmentos menores que 0,25 ha ao polígono vizinho com a maior borda em comum, com a manutenção de fragmentos isolados apenas quando classificados como nuvem espessa;
- preenchimento de áreas limpas de até 1 ha no interior das nuvens e incorporação de polígonos contidos em outros;
- simplificação das bordas com tolerância de 10 m, sem a criação de vãos entre polígonos vizinhos.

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

Este código é distribuído sob a licença [GNU GPL v3.0](../LICENSE). São permitidos o uso, a modificação e a redistribuição, desde que as versões distribuídas mantenham a mesma licença.
