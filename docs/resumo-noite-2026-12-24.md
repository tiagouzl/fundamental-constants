# Resumo da noite — programa de descoberta (2026-12-23/24)

> **Nota:** registro anterior à errata do HG-08. A linha HG foi encerrada
> após o HG-08b; ver `relatorio-negativo-hg.md`. O AD-02 original tinha
> C/D inválidos; a reexecução corrigida está em `RESULTS_AD02B.md` e
> não reproduziu "uniforme vence" na mediana.

## O que foi estabelecido

- Blind Discovery 01-03: Qwen2.5-0.5B nao extrai, nao conduz
  e nao interpreta; so transcreve parametro de ferramenta.
- SR-01 a SR-04: busca simbolica propria empata a mediana do
  AIC, sem recuperar familias (log+seno nunca emergiu).
- AD-01 a AD-05: divergencia e o baseline forte de aquisicao
  com hipoteses razoaveis (pareado); no AD-02 original uniforme
  vencia, mas C/D eram invalidos e o AD-02b corrigido nao
  reproduziu isso na mediana (recuperacao segue rara);
  qualidade das hipoteses domina.
- HD-01 a HD-04: invariantes ajudam com repertorio proximo,
  pouco fora dele; geracao sem repertorio nao descobre leis;
  aquisicao nao resgata hipoteses fracas.
- HG-01 a HG-07: dados identificam a estrutura (oraculo
  0.002-0.004, 14-16/16); simetria e o prior util; centro
  inferido e preciso (erro 0.043); gramatica condicionada a
  simetria e o melhor mecanismo (0.033, 6/16); variantes de
  busca nao passam desse teto.

## Gargalo atual

Composicao da lei a partir da estrutura identificada.

## Proximos passos

1. Mini LLM-SR: propositor LLM maior/especializado vs feixe
   condicionado vs mutacao, leis alienigenas anti-prior.
2. PySR quando a rede permitir, mesmo protocolo selado.
3. Causal com intervencoes; memoria validada vs envenenada;
   multiagente a orcamento igualado (matriz Etapa A).
4. FCE: fechar eta=0 em p2048. Little Hawk: quantizacao,
   regra de PR pendente.
