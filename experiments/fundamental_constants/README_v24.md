# FCE v2.4 — continuação conjunta em dissipação e deformação

## Pergunta

A razão entre os parâmetros de flip dos ciclos de períodos 128, 256 e 512 continua próxima do valor universal de Feigenbaum quando variamos simultaneamente a dissipação do mapa de Hénon cúbico e sua deformação global?

O sistema é

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad y_{n+1}=b x_n.
\]

Nesta versão, não se varre uma superfície bidimensional inteira. Testa-se uma trajetória diagonal explícita no plano de controles:

\[
b=0.30+0.02s,\qquad c=0.1(b-0.30),\qquad -1\leq s\leq1.
\]

Assim, \(b\) percorre [0.28, 0.32] e \(c\) percorre [-0.002, +0.002], com os dois parâmetros mudando juntos. Essa delimitação é deliberada: a exploração preliminar mais ampla ([0.20, 0.40]) mostrou degradação de condicionamento e perda da ordem de bifurcações em alguns pontos; não foi promovida a resultado válido.

## Método

- Períodos acompanhados: 128, 256 e 512.
- Âncora central em \(b=0.30,c=0\); p128/p256 vêm das soluções já validadas, e p512 é recuperado dinamicamente uma única vez para inicializar o ramo.
- A partir da âncora, pseudo-arclength genuína em ambas as direções da trajetória \((b(s),c(s))\), sem reiniciar por burn-in em cada ponto.
- Multiple shooting com 16 segmentos como representação principal; resíduos e multiplicadores Floquet avaliados com aritmética multiprecisão de 80 dígitos.
- Em nove controles igualmente espaçados, correção independente no parâmetro fixo e comparação adicional entre 8 e 16 segmentos.
- Período primitivo verificado por retornos aos divisores próprios relevantes.

## Resultados observados

- 183 pontos de continuação: 61 por período, incluindo a âncora. Cada ramo chegou a ambos os extremos da faixa; zero falhas de continuação.
- Maior resíduo PAL: aproximadamente \(1.77\times10^{-9}\) (p512); maior erro de fechamento direto: aproximadamente \(1.35\times10^{-12}\).
- Maior resíduo Floquet de 80 dígitos ao longo dos pontos PAL: aproximadamente \(7.09\times10^{-8}\) (p512).
- Nos nove controles, 27 auditorias independentes foram tentadas. **26 passaram** com concordância 8/16 segmentos; uma auditoria p512 em \(b=0.295,c=-0.0005\) foi recusada porque o resíduo Floquet ficou em \(4.5\times10^{-7}\), acima do limite adotado. Não foi substituída por uma solução de outro ramo.
- Nos oito controles completos, a razão corrigida \(\delta_{128,256,512}=(a_{256}-a_{128})/(a_{512}-a_{256})\) teve média `4.6691813928`, desvio padrão populacional `1.00e-6` e intervalo `4.6691799796`–`4.6691827907`. A amplitude relativa entre extremos é aproximadamente `0.0000602%`.
- A diferença entre as segmentações 8/16 nos controles aceitos ficou abaixo de `1.4e-13`.

Os valores interpolados diretamente da curva PAL são menos precisos que os pontos corrigidos: não devem ser confundidos com as oito razões auditadas. O controle recusado permanece explicitamente sem razão exata auditada.

## Interpretação e limites

O resultado é evidência numérica forte de estabilidade da razão na trajetória diagonal testada, para esta família de mapas e para períodos finitos até 512. É mais informativo que variar somente \(c\), porque a dissipação também muda. Ainda assim:

1. uma única trajetória no plano \((b,c)\) não demonstra universalidade em toda a superfície de parâmetros;
2. p512 depende de uma âncora dinâmica inicial; a continuação posterior é pseudo-arclength;
3. uma das 27 auditorias de controle foi recusada por precisão insuficiente;
4. os resultados não constituem prova assintótica, descoberta de constante física ou medição experimental.

A tentativa exploratória ampla foi descartada como evidência quantitativa porque não manteve confiavelmente a sequência de bifurcações. A faixa final mais estreita é a que passou pelos critérios de validação.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v24
venv/bin/pytest -q tests/test_fce_v24.py
```

Arquivos de dados:

- `transitions_v24_joint_bc_pal.csv` — pontos PAL e estados multiple-shooting;
- `summary_v24_joint_bc_pal.csv` — razões nos nove controles;
- `audits_v24_joint_bc_pal.csv` — auditorias 8/16 segmentos, incluindo a recusa;
- `failures_v24_joint_bc_pal.csv` — falhas da continuação (vazio nesta execução).
