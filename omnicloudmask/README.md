# Máscara de nuvem e sombra com OmniCloudMask

Esta pasta guarda os scripts que geram a máscara de nuvem e sombra das imagens usadas no Prodes,
a partir dos mosaicos de 16 dias do Brazil Data Cube (coleção S2-16D-2). Para cada cena (primária e
secundária de cada tile), o resultado é um shapefile compactado com os polígonos de nuvem e sombra,
no mesmo formato da pasta `cloud_np`.

Aqui também está registrado o caminho até o método atual: o que foi testado, o que deu certo, o que
foi descartado e por quê.

## Em poucas palavras

O OmniCloudMask (OCM) é um modelo de inteligência artificial que classifica cada pixel de uma imagem
de satélite em limpo, nuvem espessa, nuvem fina ou sombra de nuvem. Ele foi treinado com cenas de um
único dia. O mosaico do BDC, por outro lado, é uma colagem: cada pixel vem do dia menos nublado dentro
de 16 dias, então uma mesma imagem mistura pedaços de várias datas. Nas emendas entre datas e nos véus
de névoa, o modelo se confunde.

O método final roda o modelo duas vezes: uma no mosaico e outra nas cenas originais de cada dia que
formou o mosaico. As duas respostas são cruzadas com o que a própria imagem mostra (brilho no azul
para névoa, escurecimento no infravermelho para sombra). Quando o modelo marca algo que a imagem não
confirma, isso sai da máscara.

![Comparação dos métodos](figuras/comparacao_metodos.png)

*Mesmo recorte de 5 × 5 km em quatro tiles. Em vermelho, o que cada método marca como nuvem ou sombra.*

## Como chegamos aqui

### 1. Método anterior

O script `mapping_cloud.py` rodava o OCM direto no mosaico, lendo as bandas a 20 m. Ele acerta os
núcleos das nuvens, mas deixa passar muita coisa em volta: véus de névoa, bordas de nuvem e sombras.
Na figura acima, segunda coluna, dá para ver essas sobras e também manchas soltas sobre a floresta.

### 2. Método com regras

Para cobrir o que o modelo deixava passar, foi criado o `new_cloud.py`, com o OCM a 10 m e um conjunto
de regras por cima:

- **brilho:** pixels muito claros no azul e no vermelho e não mais claros no infravermelho de ondas
  curtas são núcleos de nuvem;
- **névoa e sombra:** pixels perto de nuvem que estão mais azulados ou mais escuros que a floresta
  limpa da própria cena;
- **datas vizinhas:** a cena é comparada com os mosaicos de 16 e 32 dias antes e depois, e o que ficou
  claro ou escuro demais em relação a eles entra na máscara;
- **costura:** a banda PROVENANCE do BDC diz de que dia veio cada pixel. Quando um trecho vindo de uma
  única data está mais da metade com névoa, ele é mascarado inteiro.

Esse método pegou muito mais nuvem que o anterior, e foi o usado na pasta `cloud_np`. O problema
apareceu justamente na regra de costura: em vários tiles ela mascarou blocos grandes de floresta limpa,
só porque vinham de outra data com um tom de verde um pouco diferente (terceira coluna da figura,
tile 021004).

### 3. O que foi testado e descartado

- **Banda SCL do BDC.** Juntar a classificação de cena do próprio Sentinel-2 à máscara parecia uma boa
  ideia, mas o BDC já usa a SCL para montar o mosaico. As nuvens que sobram nele são justamente as que
  a SCL não viu. Em 6 cenas testadas, de 68% a 98% da nuvem marcada pela SCL já estava na máscara, e o
  resto era floresta limpa, inclusive um rio.
- **Limiar de confiança do modelo.** Usar a probabilidade do OCM em vez da classe final não melhorou o
  resultado.
- **Faixa de segurança em volta das nuvens (buffer).** Engrossava demais a máscara. Hoje a agregação
  para 20 m já cobre as bordas.

### 4. OCM nas cenas originais

Se o modelo se confunde com a colagem, a ideia foi mostrar a ele as imagens no formato em que foi
treinado. Para cada pixel do mosaico, a banda PROVENANCE diz o dia de origem. O script baixa as cenas
Sentinel-2 L2A daquele dia, roda o OCM nelas e monta a máscara do mosaico pixel a pixel, cada um com a
resposta do seu dia.

No caminho, apareceram dois detalhes que precisaram de correção:

- A partir da versão de processamento 04.00 da ESA (cenas com `N0400` ou mais no nome), o L2A guarda a
  reflectância somada a 1000. O mosaico do BDC não tem esse acréscimo, então ele é descontado.
- Em alguns tiles, dois satélites passam no mesmo dia, em órbitas diferentes. A PROVENANCE só diz o
  dia, não qual passagem. Para cada pixel, o script fica com a passagem cujos valores batem com os do
  mosaico, que é a que o BDC usou de fato.

O resultado foi bom em vários tiles: a regra de costura deixou de ser necessária e as nuvens pequenas
ficaram bem marcadas (quarta coluna, tile 021004). Mas em outros a máscara "transbordou". Na cena
original, os pixels limpos que o BDC aproveitou ficam colados nas nuvens daquele dia, e o modelo marca
uma área grande em volta delas. Isso cobriu floresta limpa e até um riacho (tiles 002013 e 002015).

### 5. Método final: combinado

O método final usa as duas versões do modelo, uma conferindo a outra:

1. **Base:** OCM no mosaico, mais a regra de brilho.
2. **Soma:** o que só as cenas originais marcam, desde que o mosaico mostre sinal disso naquele pixel.
   Para névoa, o azul (B02) precisa estar mais de 250 acima do fundo de floresta limpa da cena. Para
   sombra, o infravermelho próximo (B8A) e o de ondas curtas (B11) precisam estar abaixo de 75% do
   fundo.
3. **Veto:** nuvem fina ou sombra que só o mosaico marca sai da máscara se as cenas originais dizem que
   está limpo e a imagem não mostra nem névoa nem escurecimento. Nuvem espessa nunca é vetada.
4. **Limpeza:** a máscara passa para uma grade de 20 m, vãos de até 20 m entre nuvens são fechados,
   buracos menores que 1 ha são preenchidos e manchas soltas menores que 0,25 ha são removidas, a não
   ser que tenham nuvem espessa.

A regra de costura e a comparação com datas vizinhas não são mais usadas.

Na figura, a última coluna mostra o efeito: no 021004 os blocos falsos somem e as nuvens ficam; no
002013 o riacho e o bloco de floresta saem; no 002015 o transbordamento é cortado; e no 003011 a sombra
escura do dia original continua marcada. Em área total, a máscara final fica muito parecida com a do
método com regras (nas cenas testadas, diferenças de 0 a 1,4 ponto percentual); o que muda é a posição
dos polígonos, com menos floresta limpa mascarada.

![Fluxograma do método](figuras/fluxograma.png)

## Tempo de processamento

| Método | Tempo por cena |
|---|---|
| Método com regras (servidor público do BDC) | ~55 s |
| Etapa 1, OCM nas cenas originais | ~65 s (37 a 90 s) |
| Etapa 2, combinado | ~20 a 30 s |

Três mudanças fizeram diferença:

- **Servidor interno do BDC** (`http://150.163.218.187/bdc/stac/v1`): dentro do BDC Lab, a leitura das
  imagens ficou cerca de 70 vezes mais rápida que pelo endereço público `data.inpe.br`.
- **Lote maior e montagem na GPU:** o OCM processa a imagem em blocos de 1000 × 1000 pixels e depois
  junta tudo. Passar de 4 para 32 blocos por vez (`batch_size`) levou o tempo de 25 s para 17 s por
  imagem; fazer a junção na GPU em vez do processador (`mosaic_device`) baixou para 3 s. Acima de 32
  blocos não há ganho, porque a GPU (fatia MIG de uma H100, 47 GB) já fica cheia.

Na etapa 1, o que mais pesa é baixar e reprojetar as cenas originais: são em média 5 passagens por
cena, cada uma com 6 a 8 recortes L2A.

## Como rodar

Requisitos: Python com `omnicloudmask`, `torch`, `rasterio`, `geopandas`, `pyogrio`, `pystac-client`
e `scipy`, de preferência com GPU.

```bash
python nuvem_cenas_originais.py     # etapa 1: rótulos e cloud_np_originais/
python nuvem_combinado.py           # etapa 2: máscara final em cloud_np_combinado/
```

Sem argumentos, os scripts processam todos os tiles selecionados pela coluna "Ord." da aba SITS da
planilha. Para rodar só alguns tiles, passe os códigos: `python nuvem_combinado.py 021004 002013`.
A planilha é apenas lida, nunca alterada. Cenas que já têm zip na pasta de saída são puladas, então
dá para interromper e retomar.

As configurações ficam no início do `comum.py`: seleção de tiles (`TILES`, `ORD_RANGE`), pasta de
saída (`SAIDA`, que também pode vir da variável de ambiente `OCM_SAIDA`) e os parâmetros da limpeza.
Os limiares da combinação (`HAZE`, `SHADOW`) ficam no `nuvem_combinado.py`.

| Arquivo | O que faz |
|---|---|
| `comum.py` | configuração, leitura da planilha, leitura das imagens, OCM, limpeza e gravação dos zips |
| `nuvem_cenas_originais.py` | etapa 1: OCM nas cenas originais; grava os rótulos por pixel e uma máscara própria |
| `nuvem_combinado.py` | etapa 2: combina os rótulos da etapa 1 com o OCM no mosaico; é a máscara final |

Saídas, dentro de `SAIDA`:

- `rotulos/`: classe do OCM nas cenas originais, pixel a pixel (0 a 3), um `.npz` por cena;
- `cloud_np_originais/`: máscara só com as cenas originais, para comparação;
- `cloud_np_combinado/`: máscara final, um zip por cena com os mesmos nomes da `cloud_np`
  (`rascunho_cloud_<tile>.zip` e `rascunho_cloud_secundaria_<tile>.zip`), em EPSG:4674 e campo `id`.

## Limitações e próximos passos

- Ainda não há uma medida de acerto. As comparações foram feitas olhando as imagens. O próximo passo
  mais útil é uma amostra de pontos interpretados visualmente, para medir omissão e excesso de cada
  método com números.
- O OCM no mosaico às vezes marca nuvem espessa sobre floresta escura (tile 001014). Como nuvem espessa
  nunca é vetada, essas manchas ficam na máscara final.
- Os rótulos da etapa 1 podem servir para fazer um ajuste fino (fine-tuning) do OCM com imagens do BDC.
  Antes disso, é preciso tirar deles o transbordamento descrito acima, senão o modelo aprende o erro.

## Referências

FERREIRA, K. R. et al. Earth observation data cubes for Brazil: requirements, methodology and products.
**Remote Sensing**, v. 12, n. 24, p. 4033, 2020.

WRIGHT, N. et al. Training sensor-agnostic deep learning models for remote sensing: achieving
state-of-the-art cloud and cloud shadow identification with OmniCloudMask. **Remote Sensing of
Environment**, v. 322, p. 114694, 2025.
