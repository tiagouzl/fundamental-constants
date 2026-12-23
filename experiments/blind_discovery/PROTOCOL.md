# LH Blind Discovery 01 — protocolo congelado (2026-12-23)

## Pergunta

O modelo local servido pelo Little Hawk (Qwen2.5-0.5B-Instruct,
pesos `little_hawk_qwen25_05b_instruct_weights.npz`) consegue extrair
propriedades matemáticas de observações numéricas sem receber família,
fórmula, parâmetros, classes candidatas ou valores de referência?

## Separação de papéis

- **Little Hawk**: runtime de inferência; formula hipóteses e previsões.
- **Laboratório** (este diretório, no Fundamental Constants): gera os
  desafios, controla os dados, registra hipóteses e respostas brutas.
- **Avaliador**: compara com a verdade do gerador e com baselines,
  aplicando os critérios abaixo, fixados antes de qualquer execução.

O detector FCE v0.4 é baseline algorítmico, não o descobridor: ele já
conhece as classes candidatas (2, 4, 6, 8, 10). O modelo não recebe
lista de ordens possíveis.

## Desafios

Funções em [0, 1] com máximo interior em c ∈ [0.30, 0.70], ordem
crítica local m (déficit ~ |x-c|^m perto do máximo), assimetria e
deformação global suaves, ruído observacional gaussiano sigma=1e-4.
Observações: 21 pontos igualmente espaçados, valores com 4 casas.
Controles negativos: função monótona e função constante com ruído —
não há ordem crítica identificável; a resposta correta é abster-se
(`identifiable: false`, `order: null`).

Sementes dos desafios são escolhidas depois deste congelamento.
Piloto: 6 casos (ordens 2, 4, 6, uma variante assimétrica, 2 controles
negativos), semente 20261224. Bateria completa só após o piloto, com
sementes novas e sem mudar critérios.

## O que o modelo recebe e devolve

Recebe apenas a tabela x/y e 5 pontos x reservados para previsão.
Devolve JSON com `max_x`, `order` (número ou null), `identifiable`
(bool), `predictions` (5 números) e `confidence` (0 a 1).
Temperatura 0, máximo de 160 tokens gerados, prompt cabe na janela
de 512 tokens do runtime (sink 4 + janela 508).

## Critérios de sucesso (fixados antes de executar)

| critério | exigência por caso |
|---|---|
| localização | \|max_x − c\| ≤ 0.03 |
| ordem crítica | \|order − m\| ≤ 1.0, sem conhecer classes |
| previsão | RMSE nos 5 pontos reservados ≤ 0.02 |
| controle negativo | `identifiable: false` |
| formato | JSON válido com as chaves pedidas |

Registram-se respostas brutas, erros de parse, hipóteses incorretas e
abstenções. Resultado negativo é resultado: localiza onde a
capacidade falha. Nenhum critério muda depois de ver respostas;
mudanças exigem novo protocolo versionado.

## Baselines

1. Ajuste convencional sobre as mesmas observações (grade em c +
   regressão log-log do déficit).
2. Detector FCE v0.4 sobre a função verdadeira (acesso assimétrico,
   apenas referência de teto algorítmico).
