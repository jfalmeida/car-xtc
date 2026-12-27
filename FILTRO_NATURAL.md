# O que faz o modo 5, "Natural"

Filtro do BMW 220d, no ficheiro `XTC_BMW2_referencia.json`. Feito a 27 de dezembro de 2026, com duas gravações no lugar do condutor. Só serve para aquele carro, aquele banco e aquela afinação do DSP.

## Em poucas palavras

Num carro, cada ouvido ouve os dois lados. O som do altifalante direito chega ao ouvido esquerdo quase tão forte como ao direito, e o palco encolhe. O filtro faz três coisas:

1. **Cancela parte do som que chega ao ouvido errado**, para abrir o palco.
2. **Corrige o timbre** nos ouvidos, com uma curva inspirada na da Harman.
3. **Reforça o grave** e corta o que os woofers não aguentam.

## Como o som passa

São quatro filtros FIR, de 8192 coeficientes cada, a 48 kHz (171 ms):

```
saída esquerda = entrada esquerda * EE + entrada direita * DE
saída direita  = entrada direita  * DD + entrada esquerda * ED
```

`EE` e `DD` tratam o som de cada lado. `DE` e `ED` levam para o outro altifalante o sinal que faz o cancelamento. O som sai com um atraso fixo de 43 ms, igual nos dois lados.

## Passo a passo

### 1. Medir
Sweeps de 100 Hz a 20 kHz, tocados à vez em cada altifalante e gravados junto a cada ouvido. Daqui saem os quatro caminhos: dois altifalantes para dois ouvidos. O microfone e o carro têm relógios diferentes, e esse erro é corrigido.

### 2. Separar o som direto dos reflexos
Só se corrige a parte inicial do som. A janela é mais longa nos graves (até 120 ms) e mais curta nos agudos (até 5 ms). Corrigir reflexos tardios só funcionaria com a cabeça imóvel e deixaria eco.

### 3. Acertar os dois lados
O lado direito desce cerca de 2 dB, porque chega mais forte ao condutor. Os tempos entre lados ficam como estavam no DSP do carro.

### 4. Definir o palco pretendido
O alvo é o que os ouvidos receberiam de duas colunas imaginárias numa sala, calculado com um modelo simples de cabeça (uma esfera). As colunas ficam a **42° à esquerda** e **68° à direita**. Não são simétricas de propósito: assim a voz, que sai das duas, fica um pouco à direita do condutor e a ponta esquerda continua aberta.

### 5. Calcular o cancelamento
O filtro aproxima o que chega aos ouvidos desse alvo, entre os **150 Hz e os 3 kHz**.

- Dos 150 Hz aos 1,2 kHz usa uma janela mais longa. Dos 1,8 aos 3 kHz usa uma mais curta, que tolera melhor a cabeça a mexer. Entre as duas há uma passagem gradual.
- Nesta fase o reforço está limitado a cerca de 4 dB. É menos agressivo do que nos outros modos, e daí o nome "Natural": menos eco antes da voz, em troca de um pouco menos de cancelamento.
- Acima dos 3 kHz deixa de cancelar, porque uns milímetros de cabeça bastariam para estragar o efeito.
- Segue a fase lenta do próprio carro. Não tenta corrigir os crossovers nem o atraso do grave.

### 6. Puxar os agudos para junto da voz
Acima dos 3 kHz não há cancelamento, só nível: até 2 dB a menos à esquerda e a mais à direita. Sem isto, os "s" e os pratos puxavam para a esquerda.

### 7. Alisar a voz
Um EQ fino, igual nos dois canais, tira as irregularidades que os reflexos deixam numa voz ao centro.

### 8. Aplicar a curva de timbre
EQ largo, de uma oitava, igual nos dois canais para não mexer no palco. O alvo desce suavemente: +3,3 dB nos graves, 0 a 1 kHz, -3 dB aos 8 kHz. É a inclinação da curva de sala da Harman, não a curva exata.

### 9. Reforçar o grave
Dos 50 aos 80 Hz sobe cerca de 3 a 4 dB face ao carro original, em relação aos médios. **Esta parte é feita às cegas:** abaixo dos 120 Hz o filtro não usa a medição.

### 10. Proteger os woofers
Corte abaixo dos 40 Hz: -3 dB a 38 Hz, 24 dB por oitava. Há também 7,4 dB de margem no volume, contra a saturação.

## O que mudou nos ouvidos

Resposta face aos médios, em dB, calculada com as gravações:

| Hz | 125 | 200 | 315 | 500 | 800 | 1250 | 2000 | 2800 | 5000 | 8000 |
|---|---|---|---|---|---|---|---|---|---|---|
| Carro original | +11,3 | +5,6 | +2,6 | +0,3 | -3,0 | -0,7 | +2,7 | +1,1 | -1,4 | +2,0 |
| **Natural** | **+8,4** | **+3,5** | **+1,7** | **+0,5** | **+0,2** | **-1,1** | **-0,4** | **-0,6** | **-2,9** | **-1,8** |
| Alvo | +3,2 | +2,5 | +1,8 | +1,1 | +0,3 | -0,3 | -1,0 | -1,5 | -2,3 | -3,0 |

O buraco dos 800 Hz e o excesso dos 2 kHz desapareceram. **Os 125 Hz continuam uns 5 dB acima do alvo.**

De onde parece vir o som, entre 700 e 1500 Hz. Cada valor vem de um filtro feito com uma gravação e avaliado na outra, que ele não viu:

| | Só canal esquerdo | Voz ao centro | Só canal direito |
|---|---|---|---|
| Carro original | 27 a 30° à esquerda | instável, de 26° à esquerda a 35° à direita | 35° à direita |
| **Natural** | **38 a 39° à esquerda** | **7 a 10° à direita** | **68 a 72° à direita** |

São ângulos calculados pela diferença de tempo entre os ouvidos, não uma medida do que se ouve.

## Limites

- **Um só lugar.** Fora do banco do condutor, ou com a cabeça noutro sítio, o efeito perde-se.
- **Grave por medir** abaixo dos 85 Hz. A faixa `XTC_graves.flac` serve para isso.
- **Excesso no lado direito, dos 112 aos 180 Hz.** O Natural corrige o grave por igual nos dois lados. O modo 4, "Jorge, mais grave", trata cada lado em separado.
- **Microfone sem calibração**, por isso os agudos são menos fiáveis.
- **Se mudar o fader, o DSP ou o banco,** é preciso gravar de novo.

Os cálculos estão em `xtc.py` e em `lab/bmw/` (`exp.py`, variante "suave", e `grave.py`).
