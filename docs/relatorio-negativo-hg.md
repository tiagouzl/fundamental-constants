# Relatorio de resultado negativo — linha HG (2026-12-24)

Registro: HG-08 e o DC-01 do plano externo; nao houve DC-01
separado. Desvios: geradores das familias novas escritos pelo
mesmo autor do mecanismo (nao por terceiro cego); orcamento
da busca aleatoria fixado em 4000 expressoes, comparavel mas
nao identico ao numero de avaliacoes do feixe.

## Testado
Composicao em feixe com gramatica condicionada a simetria,
contra busca aleatoria na mesma gramatica, kernel e controle
nulo, em 48 tarefas de 12 familias novas + 30 nulos.

## Falhou
Recuperacao 13/48 nos dois (pares: ambos 11, so A 2, so B 2,
nenhum 33); diferenca pareada de OOD mediana 0.0, A vence
18/48. Kernel melhor em mediana OOD (0.058 vs 0.116), pior
em recuperacao (3/48) — criterios nao diretamente
comparaveis entre preditor e gerador simbolico.

## Nao se pode concluir
- Que o ganho do HG-06 veio do condicionamento (faltaria
  aleatoria com/sem condicionamento nas mesmas tarefas).
- Que 0.033 -> 0.116 e sobreajuste (conjuntos diferentes;
  familias novas podem ser mais dificeis).
- Que simetria nao ajuda em geral; so que este feixe nao
  acrescenta sobre sorteio nesta gramatica.

## Decisao
Arquitetura encerrada pela regra dura pre-registrada.
Hipotese nova possivel, sem credito herdado: extrair
estrutura simbolica de preditor que generaliza melhor
(kernel). Repositorio publico para auditoria:
github.com/tiagouzl/fundamental-constants — protocolos
commitados antes dos resultados em cada experimento.
