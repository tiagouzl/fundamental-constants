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

## Errata (auditoria externa, 2026-12-24)

O HG-08 deu a A e B apenas u=(x-centro)^2, apagando o sinal;
6 das 12 familias nao sao pares e tiveram recuperacao 0/24.
Ablacao post-hoc com u=x-centro: A 13->21, B 13->27,
medianas 0.025/0.016 vs kernel 0.058. A decisao de encerrar
se mantem (A nao vence B), mas a conclusao sobre o kernel e
a degradacao 0.033->0.116 eram em grande parte artefato da
entrada par. A/B tambem recebiam o centro verdadeiro; o
kernel nao. Correcao: HG-08b pre-registrado, sementes novas,
centro inferido, duas transformacoes disponiveis.

HG-08b (`78df7d4`): recuperacao A 17/48, B 20/48, kernel
2/48; A nao superou B pela regra pre-registrada. Arquitetura
permanece encerrada. Redacao precisa: o feixe nao demonstrou
ganho sobre sorteio (discordantes 4 vs 7, McNemar p~0.55);
a motivacao de extrair estrutura do kernel perde a base
nestas 12 familias e neste dominio, sem descartar a ideia
em geral. Licao: teste de representabilidade antes de
congelar protocolo.
