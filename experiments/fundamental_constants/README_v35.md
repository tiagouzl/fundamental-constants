# FCE v3.5 — tentativa de ampliar a memória transversal

## Objetivo

Estender o teste v3.4 de `eta = ±0.01` para intensidades maiores, preservando os períodos 128, 256 e 512 e a auditoria completa de Floquet.

## Tentativas e limites encontrados

1. A continuação direta a partir de `eta=0`, com passos `0.0025`, completou p128 e p256 para `eta=-0.05`, mas falhou ao corrigir p512 no primeiro passo `eta=-0.0025` (norma do resíduo `5.22e-3` após 2400 avaliações). Isso é falha do corretor/continuação, não evidência de que a cascata desapareceu.
2. Reduzindo o passo para `0.00125`, a continuação chegou a p128 e p256 para `eta=-0.025`, com auditoria 8/16 segmentos e Floquet aprovadas. A etapa p512 permaneceu computacionalmente pesada.
3. Uma tentativa posterior, iniciada nas órbitas já validadas em `eta=±0.01` da v3.4, foi interrompida preventivamente quando a temperatura do processador atingiu 87 °C. Nenhum resultado v3.5 incompleto foi aceito como solução ou gravado como dado validado.

## Conclusão

A v3.4 continua sendo o último conjunto completo e validado. A v3.5 não estabelece limite físico para a robustez em `eta`: os obstáculos observados são numéricos (continuação/corretor) e operacionais (temperatura do equipamento). O próximo avanço deve reduzir o custo do corretor ou executar a continuação com controle térmico, retomando a partir dos estados auditados da v3.4.
