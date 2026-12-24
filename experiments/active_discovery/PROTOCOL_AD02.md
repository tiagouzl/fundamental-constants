# AD-02 — descoberta sob ignorância estrutural (2026-12-24)

Desenho de Tiago. Famílias geradoras inéditas (ausentes da
biblioteca do AD-01 e das famílias do SR): tanh saturante,
raiz+linear, polinômio cúbico, exp amortecida oscilante,
logística, x·log. 2 sementes cada = 12 casos + 3 negativos.

- Inicial: 20 pontos em [0,1]. Orçamento: 20 consultas em
  [-0.3,1.3], em 4 lotes de 5 (aquisição recalculada por lote).
- Descoberta final: busca simbólica SR-03 E sobre os 40 pontos.
- Grupos: A aleatória, B uniforme, C divergência (hipóteses da
  biblioteca paramétrica do AD-01), D ganho de informação
  (idem), E divergência com hipóteses geradas pela própria
  busca simbólica (4 sementes, sem biblioteca próxima).
- Avaliação: OOD em [-0.5,-0.3]∪[1.3,1.6], recuperação,
  explosões, abstenção (BIC da expressão vs constante),
  assinatura estrutural quando definida.

Hipótese: C/D/E superam A/B; E mostra se a aquisição funciona
sem biblioteca próxima das respostas.
