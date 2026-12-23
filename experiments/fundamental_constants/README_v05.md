# FCE v0.5 — previsão cega em perfis transcendentes

## Pergunta

A ordem local do máximo de uma função é suficiente para antecipar a classe dinâmica observada em uma família de mapas unimodais?

## Desenho do experimento

A v0.5 amplia a bateria para perfis construídos com funções transcendentes:

\[
q(x)=1-\cos\left(\frac{\pi(2x-1)}{2}\right),\qquad
g_m(x)=1-q(x)^{m/2}(1+a(2x-1)).
\]

Foram testadas ordens críticas m = 2, 4 e 6, cada uma com simetria (a=0) e assimetria suave (a=0,18). Como q(x) é proporcional a (x-1/2)^2 perto do máximo, o déficit dominante tem ordem m. A modulação assimétrica não altera esse termo dominante.

O detector recebe somente uma função escalar amostrável e o domínio. Não recebe m, a posição crítica, nem o nome da família. Depois da previsão, um caminho separado constrói o mapa dinâmico F(x;r)=r*g_m(x) e localiza parâmetros superestáveis para períodos que dobram sucessivamente. As razões entre intervalos de parâmetros são calculadas sem inserir constantes de referência no detector.

## Resultado observado

| Perfil | Ordem estimada | Classe prevista | Última razão dinâmica |
|---|---:|---:|---:|
| Transcendente, ordem 2, simétrico | 1,9998 | 2 | 4,66810567 |
| Transcendente, ordem 2, assimétrico | 1,9998 | 2 | 4,66795653 |
| Transcendente, ordem 4, simétrico | 3,9996 | 4 | 7,28335180 |
| Transcendente, ordem 4, assimétrico | 3,9996 | 4 | 7,28289052 |
| Transcendente, ordem 6, simétrico | 5,9162 | 6 | 9,30249972 |
| Transcendente, ordem 6, assimétrico | 5,9160 | 6 | 9,30181786 |

A estimativa da ordem 6 é menos precisa, em parte pela planura do máximo e pela precisão finita em ponto flutuante. Ainda assim, a classe discreta foi identificada nos seis casos.

## Interpretação e limites

- O resultado mostra que, nestas famílias construídas, a estrutura local permite antecipar a classe de ordem crítica e separar sequências dinâmicas com razões finitas diferentes.
- Isso não é uma descoberta independente de uma nova constante. As funções foram deliberadamente construídas para ter ordens críticas conhecidas.
- A concordância entre previsão local e dinâmica é uma validação interna controlada, não uma demonstração de que a ordem local determina sozinha toda a dinâmica de qualquer sistema.
- As razões exibidas são estimativas em número finito de duplicações. Não devem ser tratadas como limites assintóticos.
- O experimento ainda não testa ruído dinâmico, acoplamento entre variáveis, mapas não unimodais ou sistemas físicos medidos experimentalmente.
- A classe é escolhida entre ordens candidatas discretas; ordens fora do conjunto podem ser classificadas incorretamente.

## Execução

    venv/bin/python -m experiments.fundamental_constants.fce_v05
    venv/bin/python -m pytest tests/test_fce_v05.py -q

Resultados numéricos: results_blind_v05.csv.

