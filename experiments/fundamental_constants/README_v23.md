# FCE v2.3 — continuação pseudo-arclength do ramo p512

## Método

A solução p512 em \(c=-0.010\) é recuperada dinamicamente apenas para estabelecer a âncora inicial. A partir dela, a continuação não fixa \(c\): resolve simultaneamente os 17 resíduos de multiple shooting/flip e uma condição de comprimento de arco. A coordenada de deformação é escalada por 0.01 para equilibrar as variáveis.

- Mapa: \(x'=1-a x^2+c x^3+y,\;y'=0.30x\).
- Período 512, 8 segmentos.
- Tangente calculada como vetor nulo da Jacobiana aumentada (SVD).
- Preditor tangencial e corretor Newton com hiperplano de pseudo-arclength.
- Passo adaptativo, com redução em caso de falha.
- Validação de fechamento, resíduos e período primitivo (divisores até 256) em cada ponto.
- Comparação com a varredura independente v2.2 em 11 valores de controle.

## Limitação

A âncora ainda depende de recuperação dinâmica e a continuação segue um ramo local a partir dela. O teste não é uma descoberta cega de uma constante: é uma validação numérica de ramo e de consistência. Uma eventual dobra em \(c\) pode ser atravessada pela pseudo-arclength, ao contrário da continuação com \(c\) fixo.

## Reprodução

    venv/bin/python -m experiments.fundamental_constants.fce_v23
    venv/bin/pytest -q tests/test_fce_v23.py


## Resultados observados

- Continuação pseudo-arclength genuína completou o ramo de `c=-0.010` até `c=+0.010` em 28 passos pseudo-arclength aceitos, além da âncora; o registro final adicional é uma projeção no plano c=+0.010.
- A coordenada `c` permaneceu monotônica nesta faixa; o teste não precisou atravessar uma dobra, mas o corretor não fixa `c` e está preparado para fazê-lo.
- Passo de arco adaptativo observado: 0.05–0.075; 24 avaliações do corretor por passo aceito.
- Maior resíduo do corretor: `9.24e-10`; defeito máximo da tangente: `3.34e-14`.
- Maior erro de fechamento direto p512: `5.23e-14`.
- Em 11 pontos de controle, a interpolação do ramo pseudo-arclength difere dos valores independentes v2.2 em no máximo `1.11e-7`.
- As segmentações 8/16 nos controles concordam em até `1.78e-15`.
- Cinco controles receberam auditoria Floquet de 80 dígitos em ambas as segmentações; resíduo flip máximo: `1.33e-9` (8 segmentos) e `2.29e-10` (16 segmentos).
- Nenhuma falha de continuação foi registrada.

A continuação pseudo-arclength agora fornece uma verificação independente do método de recuperação por burn-in da v2.2. A concordância é muito forte numericamente, mas continua sendo evidência para esta família de mapas e para períodos finitos, não uma prova assintótica ou uma descoberta de constante física.
