# Ideias a explorar

## Traseiros a ajudar a frente (27 de dezembro de 2026)

**Estado:** só simulado. Nada medido nem ouvido.

**Ideia do João e do Jorge:** no BMW 220d com Musway D8, usar as colunas de trás (BMR de 4", em free air, por confirmar) para melhorar o som **à frente**. A ambiência para quem vai atrás é um extra, não o objetivo.

**Como:** filtros FIR fixos, 2 entradas para 4 saídas. Os traseiros não tocam a música: tocam só a correção que ajuda os ouvidos do condutor a receber o que devem.

**O que a simulação diz** ([contas](lab/rear/result.md)):

1. O maior ganho no grave **não precisa dos traseiros**: é levar o filtro da frente dos 150 até aos 55 Hz.
2. Os traseiros melhoram o palco sobretudo entre os 300 e os 700 Hz, cerca de 3 dB.
3. O tempo entre frente e trás tem de estar certo a cerca de 0,1 ms. Medir tudo na mesma gravação, sem mexer no microfone.

**Próximos passos:**

- [ ] Gravar a `XTC_graves.flac` duas vezes e fazer o filtro da frente até aos 55 Hz.
- [ ] Confirmar modelo, posição e cortes dos BMR.
- [ ] Faixa nova que meça frente e trás na mesma gravação.
- [ ] Refazer as contas com essa medição. Só avançar se o ganho aparecer na passagem que o filtro não viu.

**Caixa para isto (por decidir):** Teensy 4.1 com ADC estéreo e 8 saídas, entre o rádio e o D8. Distribuição pensada: 2 canais para a frente, 2 para trás, 1 para sub, 3 livres. Para ouvir antes de construir: Mac com CamillaDSP e uma interface de 4 saídas.
