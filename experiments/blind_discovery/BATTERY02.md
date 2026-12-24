# LH Blind Discovery 02 — pré-registro da bateria (2026-12-23)

Correções de desenho após o piloto, registradas antes de executar:

1. Prompt final sem `[5 numbers]` (induzia resposta literal `[5]`);
   exemplo de lista com cinco zeros e instrução explícita.
2. Caso ambíguo calibrado pelo ruído: déficit máximo 0.00015 contra
   sigma=1e-4 — indistinguível de constante na precisão disponível;
   abstenção é a resposta correta também para quem usa ferramenta.
3. Escolha de exatamente **uma** ferramenta na primeira fase, sem
   `compare_models` no menu: a escolha certa varia por caso
   (crítico→fit_power_law, monótono→fit_linear, constante/ambíguo→
   fit_constant) e o par estereotipado do piloto não basta.
   `tool_choice_ok` mede essa escolha adaptativa.

12 casos, semente 20261227: ordens 2, 4, 6 (2 cada), 2 monótonos,
2 constantes, 2 ambíguos. Grupos B, C, D; execução sequencial.
Critérios por caso idênticos ao PROTOCOL02.md. Resultado publicado
como vier em `results02_battery.json` / `RESULTS02_battery.md`.
