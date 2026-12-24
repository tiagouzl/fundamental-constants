# Arquiteturas para descoberta científica automatizada — mapa de possibilidades para um laboratório pequeno

*Relatório de pesquisa bibliográfica, fontes lidas via índice web em 2026-12-23 (`index`, não `verified live`). Separa, sempre que possível, fato estabelecido / resultado reproduzido de alegação dos autores. Custos são ordens de grandeza reportadas, não medições próprias.*

## Resumo

A lição transversal da literatura **não** é “LLMs descobrem” nem “LLMs não servem”. É mais específica e mais útil para o vosso caso:

1. **Onde houve descoberta verificável e nova, havia um verificador externo barato e impiedoso** — avaliador matemático (FunSearch, AlphaEvolve), ajuste numérico a dados (LLM-SR, LaSR), experimento físico (Adam, Robin, Co-Scientist) ou prova/construção executável. O LLM propõe; quem decide não é o LLM.
2. **Onde o verificador era fraco, textual ou o próprio modelo** (revisor automático, “novidade” julgada por busca de palavras-chave, difração analisada sem checagem de novidade), surgiram os fracassos documentados: AI Scientist com números alucinados e ideias velhas classificadas como novas; A-Lab com a alegação de novidade retirada em correção na *Nature*.
3. **Os métodos determinísticos/simbólicos continuam a ser a linha de base a bater** em recuperação de leis a partir de dados numéricos limpos ou moderadamente ruidosos — coerente com o vosso resultado prévio (ajuste não linear + AIC resolveu; LLM 0,5B sozinho falhou estereotipadamente). A pergunta aberta não é substituí-los, é se um propositor (LLM pequeno, evolução, memória) **acrescenta** algo sobre eles a orçamento igualado.
4. **Multiagente, debate e memória têm evidência muito mais fraca do que o marketing sugere** quando o controlo é justo (mesmo número de amostras/compute): grande parte do ganho é efeito de ensemble/voto, não de “conversa entre agentes”.
5. Para CPU modesta e modelos locais de 1–3B, o caminho informativo é uma escada de experimentos discriminantes baratos, nesta ordem: regressão simbólica vs. AIC → desenho experimental ativo discriminante → híbrido LLM-propositor + verificador determinístico (mini LLM-SR/LaSR) → evolução de programas com arquivo de diversidade (mini FunSearch/MAP-Elites, com e sem LLM) → descoberta causal com intervenções e abstenção → memória/transferência validada → multiagente a orçamento igualado → só então um “cientista” ponta-a-ponta.

## Contexto, restrições e protocolo comum de teste

Restrições assumidas da missão: CPU modesta, Python/NumPy, sem GPU grande; modelos locais até ~1–3B parâmetros viáveis. Experiência prévia dada pela missão (não verificada nesta pesquisa): LLM de 0,5B falhou sozinho, com ferramentas, iterativo e como intérprete, em tarefas cegas de recuperar propriedades matemáticas (máximo, ordem crítica, previsão, abstenção em controlos negativos); algoritmos determinísticos resolveram.

Para que cada experimento abaixo seja discriminante — e não mais uma demonstração — recomenda-se um **protocolo comum congelado antes de ver resultados**:

- **Gerador inédito e selado:** famílias de funções/sistemas geradas por código vosso, com parâmetros e sementes fora de qualquer prompt; incluir famílias “parecidas mas diferentes” das clássicas (para punir recitação) e transformações algébricas (resolver para outra variável, como no LLM-SRBench).
- **Controlos negativos obrigatórios:** ruído puro, dados baralhados, função constante, sistema sem efeito causal, máximo na fronteira/inexistente. Métrica inclui **abstenção correta**, não só acerto.
- **Orçamento igualado:** mesmo tempo de CPU, mesmo nº de avaliações do verificador, mesmo nº de amostras do LLM entre condições. Sem isto, “multiagente ganha” e “LLM ajuda” são ininterpretáveis.
- **Critérios congelados:** métrica primária, limiar de sucesso, regra de paragem e análise escritos antes; conjunto de teste tocado uma vez.
- **Ablações que isolam o ingrediente:** sem LLM (mutação aleatória), com pontuações baralhadas, com memória envenenada/irrelevante, com nomes de variáveis neutros vs. sugestivos (mede vazamento semântico).
- **Separar ajuste de descoberta:** reportar erro numérico **e** recuperação simbólica/estrutural **e** extrapolação fora do domínio (OOD). Bom ajuste com fórmula errada é o modo de falha clássico da regressão simbólica.

---

## 1. Modelos de linguagem para descoberta científica (LLM scientists)

### Estado da arte — o que está estabelecido vs. alegado

**FunSearch (DeepMind, *Nature* 2023/2024)** é o caso mais limpo de descoberta nova com LLM: um LLM congelado propõe versões de uma função isolada dentro de um esqueleto humano; um avaliador automático pontua; os melhores programas voltam ao prompt (*best-shot prompting*), com população em “ilhas” para diversidade. Encontrou construção de *cap set* de tamanho 512 em dimensão 8 (em apenas 4 de 140 experiências) e heurísticas de *bin packing* melhores que as usuais. Os próprios autores limitam o âmbito: funciona onde há avaliador eficiente e sinal de pontuação rico; geração de provas de teoremas está fora, por falta de sinal. Custo reportado: ordem de $10^6$ amostras por corrida, modelo rápido de código (Codey/PaLM 2), sem afinação no problema. Fonte: https://www.nature.com/articles/s41586-023-06924-6

**The AI Scientist (Sakana, 2024–)** automatiza ideia → experiências de ML → artigo → revisão automática, por ~US$15/artigo em API (alegação dos autores; uma versão posterior passou revisão cega num workshop com taxa de aceitação alta, ~70%, não numa conferência principal). A avaliação independente de Beel et al. encontrou o reverso: revisão de literatura superficial, ideias conhecidas (ex.: micro-batching em SGD) classificadas como novas, 42% das experiências a falhar por erros de código, mediana de 5 citações/artigo, números alucinados em alguns manuscritos. Ou seja: **produzir um PDF plausível está resolvido; produzir ciência fiável, não.** Fontes: https://arxiv.org/abs/2502.14297

**Robin (FutureHouse/Edison, *Nature* 2026)** e **Co-Scientist (Google, *Nature* 2026)** são os casos biomédicos mais fortes: agentes de literatura + análise de dados geram hipóteses, propõem experiências, interpretam resultados e iteram, com validação *in vitro* por humanos/laboratório (Robin: ripasudil e KL001 para degeneração macular seca; Co-Scientist: candidatos em leucemia mieloide aguda e alvos em fibrose hepática). São sistemas **semiautónomos com laboratório real no circuito** e modelos de fronteira; a parte “descoberta” é inseparável da validação experimental externa. Fontes: https://pmc.ncbi.nlm.nih.gov:443/articles/PMC13346116/ e https://arxiv.org/pdf/2502.18864v2.pdf

**Kosmos (Edison Scientific, preprint)** corre até 12 h, ~200 *rollouts* de agentes, ~42 000 linhas de código executadas e ~1 500 artigos lidos por corrida, com um “modelo do mundo” estruturado a partilhar informação entre agentes de análise e de literatura. Alegações dos autores: 79,4% das afirmações nos relatórios julgadas acuradas por cientistas independentes; 7 “descobertas”, 3 das quais reproduzem manuscritos não publicados/não acedidos. É preprint de empresa, sem replicação independente conhecida; tratar números como alegação. Fonte: https://arxiv.org/html/2511.02824v1

**Escala e especialização.** Em matemática de resposta curta, especialização compensa muito escala: modelos de ~1,5B afinados em matemática/raciocínio destilado atingem desempenhos que modelos gerais muito maiores não atingem nesses benchmarks, e a precisão sobe fortemente entre 0,5B e 1,5B em testes elementares. Mas esses benchmarks medem resolver problemas conhecidos, não descobrir leis de dados inéditos — e são vulneráveis a contaminação. Para o vosso laboratório, a hipótese testável é: **1,5–3B especializado em código/matemática como propositor** pode ser qualitativamente diferente do 0,5B geral que falhou; como juiz/intérprete autónomo, a literatura não dá razão para esperar milagre. Fonte (modelos pequenos): https://arxiv.org/html/2505.14852v1

### Adaptação a CPU pequeno, open-source, custo

- Não replicar AI Scientist/Kosmos/Robin à escala deles (modelos de fronteira, APIs, horas, laboratório). Replicar o **padrão**: propositor pequeno + verificador determinístico + arquivo de candidatos pontuados.
- Código aberto existe para AI Scientist e Robin (repositórios públicos citados nos artigos/páginas dos projetos), mas pressupõem APIs de modelos grandes e, no caso do AI Scientist, GPU para as experiências de ML. Úteis como leitura de arquitetura, não como base direta.
- Custo local realista: inferência de 1–3B quantizado em CPU é viável para centenas–milhares de propostas curtas se o prompt for curto e a saída for código/expressão, não ensaios. O gargalo passa a ser o verificador — que no vosso caso (NumPy) é barato. Isto é uma vantagem rara.

### Limitações e riscos

Recitação/memorização (equações de Feynman “descobertas” a partir dos nomes das variáveis), novidade mal julgada, números inventados quando o texto não está ancorado em execução, e custo escondido (o “US$15” exclui infraestrutura, falhas e verificação humana). Revisores automáticos medem concordância com revisores humanos em artigos existentes, não capacidade de julgar o genuinamente novo.

### Experimento discriminante

**Varredura de escala/especialização como propositor, não como oráculo.** Mesmas 40 tarefas cegas inéditas (20 com lei recuperável, 10 transformadas algebricamente, 10 controlos negativos). Condições: 0,5B geral (repetir como âncora), 1,5B matemático/código, ~3B código, cada um só a propor expressões/código que um verificador NumPy pontua (ajuste + penalização de complexidade + OOD), com orçamento igualado de propostas. Métricas congeladas: recuperação estrutural, erro OOD, abstenção nos negativos, fração de propostas executáveis. Se o especializado não bater o 0,5B **e** uma mutação aleatória informada, a frente “LLM maior” está morta para este laboratório — informação valiosa e barata.

---

## 2. Descoberta simbólica: regressão simbólica, programação genética, síntese de programas

### Estado da arte

É a frente mais madura para o vosso tipo de problema. **AI Feynman** (Udrescu & Tegmark, *Science Advances* 2020) combina redes neuronais para detetar simetrias/separabilidade/composicionalidade com busca simbólica recursiva: recuperou as 100 equações de Feynman (dados sem ruído, até 2 h de CPU por “mistério”), contra 71 do software anterior (Eureqa, comercial). Com ruído e poucos dados, o desempenho cai muito — estudos posteriores com 10 observações ruidosas por lei recuperam só cerca de metade. Fonte: https://pmc.ncbi.nlm.nih.gov/articles/PMC7159912/

**SRBench** (La Cava et al.) é a plataforma de referência: 252 problemas (130 com forma verdadeira conhecida, Feynman + sistemas dinâmicos de Strogatz; resto caixa-preta). Conclusões robustas: em caixa-preta, métodos genéticos com estimação de parâmetros (Operon, GP-GOMEA) lideram em precisão/complexidade; em recuperação exata sem ruído, AI Feynman destaca-se; com ruído, vários métodos genéticos/deep learning empatam. Nenhum método domina tudo. **LLM-SRBench** (2025) foi criado porque Feynman está memorizado pelos LLMs: 239 problemas transformados/sintéticos em 4 domínios; o melhor sistema atinge só **31,5% de acurácia simbólica**. Este número é provavelmente a estimativa mais honesta do estado da arte em “descoberta de equações sem recitação”. Fonte: https://arxiv.org/html/2504.10415v2

**Eureqa** (Schmidt & Lipson) é o ancestral comercial da regressão simbólica genética; hoje é sobretudo referência histórica — as alternativas abertas abaixo cobrem o espaço. Síntese de programas com especificação formal (família SyGuS) resolve bem problemas pequenos com especificação exata, mas não é descoberta a partir de dados ruidosos; é mais útil como verificador/gerador constrangido do que como motor principal aqui.

### Implementações open-source e custo (CPU pequeno)

| Ferramenta | Linguagem | Licença | Notas práticas |
|---|---|---|---|
| **PySR** (+ SymbolicRegression.jl) | Python + Julia | Apache-2.0 | Interface tipo scikit-learn, frente de Pareto complexidade/erro, operadores configuráveis, multithread em CPU. Primeira escolha. https://github.com/astroautomata/PySR |
| **Operon / pyoperon** | C++ + Python | MIT | Muito rápido, forte em caixa-preta no SRBench; bom segundo motor independente. |
| **gplearn** | Python puro | BSD-3-Clause | Simples, lento, sem otimização fina de constantes; útil como linha de base transparente/auditável. http://github.com:443/trevorstephens/gplearn |
| **AI Feynman** | Python | aberto (repo dos autores) | Pesado, sensível a ruído/poucos dados; usar como comparação, não base. |

Custo típico: segundos–minutos por problema pequeno em PySR/Operon com limites de complexidade sensatos; horas se se deixar a busca aberta. O custo é controlável por orçamento de iterações — ideal para comparações justas.

### Limitações e riscos

Explosão combinatória (o problema é NP-difícil em geral), *bloat* (expressões inchadas que ajustam sem explicar), constantes mal estimadas, sensibilidade extrema ao conjunto de operadores permitido (se `tanh` não estiver na gramática, nenhuma busca o inventa), e o risco central: **fórmula errada com ajuste excelente dentro do domínio e desastre fora dele**. Benchmarks clássicos sobrestimam por memorização (LLM) e por amostragem irrealista (intervalos físicos implausíveis, dados sem ruído em quantidade enorme).

### Experimento discriminante

**PySR + Operon + gplearn vs. o vosso AIC, em leis inéditas.** 60 sistemas gerados por vós (incl. composições não clássicas, ex.: máximo de função com ordem crítica fracionária, saturação + oscilação amortecida), 3 níveis de ruído, 2 tamanhos de amostra, teste OOD por extrapolação. Controlos negativos: ruído puro e dados baralhados — o método tem de **abster-se** (nenhuma expressão da frente de Pareto deve passar o limiar congelado de melhoria sobre constante). Métrica primária: recuperação estrutural + erro OOD a orçamento de CPU igualado. Isto diz, em dias, se a busca simbólica acrescenta algo ao ajuste paramétrico quando a família verdadeira **não** está na lista de candidatos do AIC — que é exatamente onde ela deveria ganhar.

---

## 3. Experimentação ativa: active learning, Bayesian optimization, desenho discriminante

### Estado da arte

Duas ideias distintas, frequentemente confundidas:

- **Bayesian optimization (BO):** otimizar uma função caixa-preta cara com poucas avaliações, usando um substituto probabilístico (tipicamente processo gaussiano) e uma função de aquisição (EI, UCB…). É o motor dos *self-driving labs*: robô de Liverpool com 688 experiências em 8 dias a otimizar fotocatalisadores; plataformas de materiais/química em circuito fechado. Resolve **otimização**, não identificação de lei: encontra onde o máximo está, não porquê.
- **Desenho experimental ótimo / discriminante (OED, BALD, ganho de informação esperado):** escolher a próxima medição que mais reduz incerteza sobre parâmetros ou que mais discrimina entre modelos rivais. Formalismo bayesiano clássico (Lindley; Chaloner & Verdinelli): maximizar $I(\theta;Y\mid d)$, a informação mútua entre parâmetros/modelo e o resultado futuro. É a formalização direta da vossa intuição de “experimento discriminante” e descendente direto do Robot Scientist **Adam** (King et al., *Science* 2009), que gerava hipóteses lógicas sobre genes de levedura, escolhia experiências que as discriminavam, executava-as roboticamente e atualizava probabilidades — 12 de 20 hipóteses confirmadas, a primeira descoberta autónoma com experimento físico. Fontes: https://www.oecd.org/en/publications/artificial-intelligence-in-science_a8d820bd-en/full-report/component-19.html

O caso de aviso é o **A-Lab** (Berkeley, *Nature* 2023): síntese robótica autónoma reportou 41 compostos “novos” de 58 alvos em 17 dias; em 2026 uma correção retirou a alegação de novidade (a maioria já era conhecida/contestada; “novo para a plataforma, não necessariamente para a ciência”). O robô e a otimização funcionaram; **a verificação da alegação falhou**. Fonte: https://scixa.com/en/article/verification-bottleneck-machine-discoveries

### Implementações e custo

- **BoTorch** (Python/PyTorch, MIT) + **Ax** (gestão de experiências sobre BoTorch, MIT): estado da arte em BO, corre em CPU para problemas pequenos; PyTorch é dependência pesada mas aceitável. https://github.com/meta-pytorch/botorch
- Para OED discriminante entre modelos paramétricos vossos, **não precisam de biblioteca**: com NumPy, amostrar parâmetros da posterior aproximada (ou bootstrap), simular resultados futuros em grelha de desenhos candidatos e estimar ganho de informação / probabilidade de discriminação correta é umas dezenas de linhas — e totalmente auditável.
- Active learning clássico (incerteza, query-by-committee, BALD) é o mesmo princípio aplicado a rotulagem/classificação.

Custo computacional: trivial à vossa escala (GP com centenas de pontos; simulações vetorizadas). O custo real é o número de medições — que é o que se quer poupar.

### Limitações e riscos

BO degrada com dimensão alta, ruído mal modelado, kernel errado e objetivos mal especificados (Goodhart: otimiza o substituto, não a ciência). OED é tão bom quanto o conjunto de modelos rivais: se a verdade não estiver entre eles, discrimina eficientemente entre erros — daí controlos negativos e um modelo “nenhum dos anteriores” explícito. Circuitos fechados físicos acrescentam falhas de hardware, deriva e caracterização automática falível (lição do A-Lab).

### Experimento discriminante

**Discriminar modelos com metade das medições.** Dois/três modelos rivais que ajustam igualmente bem os dados iniciais (ex.: ordem crítica inteira vs. fracionária; máximo interior vs. saturação) mas divergem numa região acessível. Condições: grelha uniforme, aleatório, BO (maximizar resposta) e OED (maximizar ganho de informação sobre identidade do modelo). Orçamento: 10/20/40 medições simuladas com ruído, verdade selada, incluindo caso “nenhum modelo” (controlo negativo onde a resposta certa é rejeitar todos). Métrica: probabilidade de identificar o modelo certo / erro de previsão OOD por medição. Se OED não bater grelha/aleatório aqui — o cenário feito à medida dele — não vale a complexidade; se bater, é provavelmente a vossa ferramenta mais valiosa, porque compõe com todas as outras frentes.

---

## 4. Descoberta causal

### Estado da arte e limites teóricos (aqui a teoria manda)

Famílias: **baseados em constrangimentos** (PC, FCI — testes de independência condicional → classe de equivalência de Markov), **baseados em pontuação** (GES e variantes — otimizar BIC sobre grafos), **funcionais** (LiNGAM: linear não-gaussiano; modelos de ruído aditivo), **otimização contínua** (NOTEARS, DAGMA, GOLEM — relaxar aciclicidade numa restrição diferenciável), e **predição causal invariante** (ICP, Peters–Bühlmann–Meinshausen: os pais diretos de $Y$ são o conjunto cuja relação com $Y$ é invariante entre ambientes/intervenções).

Facto estabelecido que deve disciplinar expectativas: com dados apenas observacionais e pressupostos padrão (Markov + fidelidade), só a **classe de equivalência** é identificável — orientações fora de v-estruturas não são determinadas pelos dados, por muitos que sejam. Quebrar a equivalência exige pressupostos funcionais fortes (não-gaussianidade, ruído aditivo, variâncias iguais…) ou **intervenções**. Benchmarks sintéticos são notoriamente enganadores: artefactos de geração (ex.: *varsortability* — variância marginal crescente ao longo da ordem causal) fazem baselines triviais como “ordenar por variância e regredir” empatar com NOTEARS/GOLEM. Grafos nomeados clássicos (Asia, Sachs…) estão memorizados pelos LLMs: acertar neles mede recordação, não descoberta. Fontes: https://arxiv.org/pdf/1501.01332 (ICP); discussão de benchmarks/varsortability nas fontes de causalidade consultadas.

### Implementações e custo

- **causal-learn** (Python puro, MIT): PC, FCI, GES/FGES, LiNGAM, etc.; tradução/expansão do Tetrad. Primeira escolha. https://github.com/py-why/causal-learn
- **DoWhy** (Python, MIT): inferência causal dado um grafo (identificação, estimação, refutação) — complementar, não descobre estrutura sozinho. **EconML** (MIT/BSD conforme componente): efeitos de tratamento heterogéneos. **lingam** (Python, MIT): DirectLiNGAM.
- Custo: segundos–minutos para dezenas de variáveis e milhares de linhas em CPU; PC explode combinatorialmente com grau alto — limitar profundidade de condicionamento.

### Limitações e riscos

Confundidores latentes (FCI mitiga, não resolve), fidelidade violada, testes de independência sem poder em amostras pequenas, seleção de variáveis que já embute a resposta, e a tentação de reportar um DAG único quando os dados só sustentam uma classe — o equivalente causal de não se abster nos vossos controlos negativos.

### Experimento discriminante

**SCMs sintéticos inéditos com e sem intervenção.** Gerar 30 grafos aleatórios (5–10 nós, mecanismos lineares e não lineares, ruído gaussiano e não-gaussiano), dados observacionais + 2 ambientes intervencionais. Métodos: PC, GES, DirectLiNGAM, NOTEARS (implementação simples ou via biblioteca), ICP para pais de um alvo. Controlos: variáveis independentes (resposta certa: grafo vazio/abstenção), confundidor latente (resposta certa: não afirmar direção), e renomeação neutra das variáveis. Métricas: SHD/F1 sobre esqueleto e sobre orientações **identificáveis**, taxa de afirmações direcionais falsas. Hipótese a testar: intervenções + ICP reduzem afirmações falsas vs. métodos observacionais — e todos falham graciosamente (abstêm-se) ou não.

---

## 5. Arquiteturas híbridas LLM + ferramentas / simbólico / verificadores

### Estado da arte

É, para o vosso laboratório, a frente com melhor razão evidência/custo, porque formaliza “LLM propõe, matemática decide”:

- **LLM-SR** (Shojaee et al., ICLR 2025): LLM gera esqueletos de equações como programas; otimizador numérico ajusta constantes; busca evolutiva sobre esqueletos; *buffer de experiência* com hipóteses bem pontuadas entra no prompt para refinamento iterativo. Com GPT-3.5/Mixtral-8×7B, bateu baselines de regressão simbólica em 4 problemas desenhados anti-recitação, sobretudo OOD. Ablações dos autores: descrição em linguagem natural, feedback dos dados e otimização de parâmetros são todos necessários. Fonte: https://arxiv.org/html/2404.18400v2
- **LaSR** (Grayeli et al., NeurIPS 2024): sobre PySR, um LLM abstrai “conceitos” textuais das melhores hipóteses (ex.: “decaimento exponencial”), evolui a biblioteca de conceitos e guia mutação/crossover com probabilidade pequena (1–10% das operações), preservando a busca genética. Alegação dos autores: 66–72/100 equações de Feynman (conforme configuração/versão) vs. 59 do PySR, e vantagem grande em tarefas sintéticas anti-vazamento. Números de Feynman devem ser lidos com desconto de memorização; o resultado sintético é o interessante. Fonte: https://arxiv.org/html/2409.09359v2
- **FunSearch/AlphaEvolve** são o mesmo padrão noutro domínio (programas + avaliador), ver §6.
- Verificadores formais/CAS (SymPy), testes de unidade, checagem dimensional e de simetrias são verificadores baratos subutilizados: rejeitam propostas antes do ajuste caro e, crucialmente, **não partilham os vieses do propositor**.

### Implementações e custo

LLM-SR e LaSR têm código público ligado aos artigos; LaSR assenta em PySR (Julia) + LLM. Mas a arquitetura é simples de reimplementar à vossa escala: propositor 1,5–3B local → parser/validador (sintaxe, dimensões, domínio) → otimizador de constantes (SciPy/NumPy) → pontuação (erro + complexidade + OOD interno) → arquivo dos melhores → prompt seguinte com exemplos pontuados. Custo dominado por inferência de propostas curtas; centenas de iterações são viáveis em CPU se o prompt não crescer sem controlo.

### Limitações e riscos

O propositor pode enviesar a busca para o que soa familiar (prior científico é faca de dois gumes: ajuda em leis reais, atrapalha em leis inventadas — exatamente o vosso teste cego). *Buffer* de experiência pode colapsar diversidade e amplificar um erro inicial. E há o risco de atribuição: sem ablação “mutação aleatória com o mesmo verificador”, não se sabe se o LLM acrescentou algo.

### Experimento discriminante

**Mini LLM-SR vs. PySR vs. mutação aleatória, orçamento igualado.** 40 leis inéditas (metade “fisicamente plausíveis”, metade deliberadamente alienígenas — ex.: termos que nenhum prior sugeriria). Três condições com o mesmo verificador e o mesmo nº de avaliações: (a) PySR sozinho; (b) híbrido com LLM 1,5–3B; (c) híbrido com propositor aleatório/gramatical (sem LLM). Controlos negativos e abstenção como antes. Leitura: se (b) > (a) nas plausíveis mas (b) < (c) nas alienígenas, aprenderam algo profundo sobre o prior; se (b) ≈ (c) em tudo, o LLM é decoração cara e a evolução é que trabalha.

---

## 6. Evolução e busca automatizada de hipóteses/programas

### Estado da arte

**FunSearch** (§1) e **AlphaEvolve** (DeepMind, 2025) são a mesma ideia escalada: evoluir programas (AlphaEvolve: ficheiros inteiros via *diffs*, ensemble Gemini Flash/Pro, base de dados inspirada em MAP-Elites + ilhas, cascata de avaliação barata→cara). Resultados alegados/estabelecidos: algoritmo de multiplicação de matrizes 4×4 complexas com 48 multiplicações (melhoria sobre Strassen nesse regime), melhoria em ~20% de mais de 50 problemas abertos de construção matemática, ganhos de engenharia internos à Google. Limitação declarada pelos autores: **precisa de avaliador automático**; ciências naturais sem simulador estão fora do âmbito principal. Fonte: https://thakur-nandan.github.io/learning-stack/agents/autonomy/alphaevolve/

**Quality-diversity / MAP-Elites** (Mouret & Clune, 2015): em vez de um único ótimo, manter o melhor indivíduo em cada célula de um espaço de características escolhido pelo utilizador (ex.: complexidade × tipo de termo). Ilumina o espaço de busca, preserva *stepping stones* e frequentemente encontra ótimos globais melhores que busca de objetivo único. Para descoberta, o arquivo **é** um resultado científico: mostra que famílias de hipóteses conseguem que desempenho. Fonte: https://arxiv.org/abs/1504.04909?context=cs

Programação genética clássica (§2) é o caso particular em que o genoma é uma expressão; evolução de programas generaliza para heurísticas, estratégias experimentais, e até algoritmos de busca (meta-evolução).

### Implementações e custo

- **pyribs** (Python, MIT): MAP-Elites/CMA-ME e variantes, domínios contínuos de dimensão fixa. https://pypi.org/project/ribs/
- **DEAP** (Python, LGPL): caixa de ferramentas clássica de computação evolutiva. Implementação de FunSearch: os autores libertaram o pipeline evolutivo de *thread* única, sem LLM/sandbox/infraestrutura distribuída — suficiente como esqueleto.
- Custo: o da avaliação × população × gerações. Com avaliador NumPy de milissegundos, $10^5$–$10^6$ avaliações em CPU são realistas; com LLM como operador de mutação, a inferência domina e deve ser usada com parcimónia (cf. LaSR: 1–10% das operações).

### Limitações e riscos

Goodhart puro: a evolução explora qualquer buraco do avaliador (incl. *bugs* e vazamento do conjunto de teste) com uma criatividade que nenhum humano iguala — o avaliador tem de ser tratado como código de segurança. Convergência prematura sem diversidade; características do arquivo mal escolhidas iluminam o espaço errado; e “melhor pontuação” ≠ “melhor ciência” quando a pontuação é um proxy.

### Experimento discriminante

**Evoluir uma heurística/estratégia, não uma resposta.** Exemplo à vossa medida: evoluir a estratégia de amostragem para localizar o máximo/ordem crítica de funções cegas com orçamento fixo de medições (o genoma é um programa curto de decisão). Condições: estratégia humana simples (grelha+refinamento), evolução com mutação aleatória, evolução com mutação por LLM pequeno, MAP-Elites (características: agressividade de exploração × complexidade do programa) vs. objetivo único. Teste em famílias de funções **não usadas na evolução**, controlos negativos incluídos. Métrica: erro por medição e generalização. Isto testa evolução onde ela é forte (otimizar procedimento verificável) sem pedir ao LLM que “saiba” a lei.

---

## 7. Sistemas multiagentes para ciência

### Estado da arte — e o problema do controlo justo

Sistemas de referência: **Robin** (literatura Crow/Falcon + análise Finch), **Co-Scientist** (geração, reflexão, ranking por torneio, evolução, meta-revisão), **Kosmos** (análise + literatura com modelo do mundo partilhado), **AI Scientist** (ideação/experiência/escrita/revisão). Todos usam modelos de fronteira e, nos casos convincentes, validação externa.

A evidência sobre o ingrediente “multiagente” em si é muito mais fraca. Debate entre agentes (Du et al.) melhora sobre um agente único, mas estudos com **orçamento igualado** encontram repetidamente que amostrar o mesmo modelo várias vezes e votar (*self-consistency*) iguala ou bate o debate, com menos tokens e tempo; personas podem custar precisão em modelos pequenos; e meta-análises recentes de comparações publicadas encontram sistemas multiagente a empatar/perder na maioria das comparações justas, custando várias vezes mais. Onde multiagente plausivelmente ajuda de verdade: **divisão de trabalho com ferramentas/artefactos diferentes** (literatura vs. código vs. laboratório), contextos separados quando um contexto único degrada, e paralelismo/latência — não “várias vozes a conversar”. Fontes: https://aifrontierpost.com/articles/multi-agent-systems-research/ e https://geepity.com/2609.35875/

Papéis de formulador/crítico/replicador só valem se o crítico/replicador tiver **acesso a evidência independente** (executar código, dados novos, verificador formal). Um crítico que é o mesmo modelo a reler o texto partilha os erros e tende a produzir concordância confiante — o análogo do revisor automático do AI Scientist.

### Implementações e custo

Frameworks de agentes abundam, mas para o vosso laboratório a implementação honesta é um *loop* vosso com papéis como prompts e artefactos partilhados em ficheiros (hipóteses, pontuações, código). Custo: multiplicativo no nº de agentes × rondas; com modelo local pequeno, o custo é tempo de CPU e, sobretudo, complexidade de depuração.

### Limitações e riscos

Custo sem ganho, consenso errado, perda de contexto em transcrições longas, atribuição impossível sem ablações, e superfície de falha maior (cada agente pode alucinar para o seguinte, que o cita como facto — risco real em sistemas tipo Kosmos, mitigado lá por citações a código/literatura).

### Experimento discriminante

**Três papéis vs. um agente com o mesmo orçamento.** Tarefa: propor e testar hipóteses sobre sistemas cegos. Condições com o mesmo total de chamadas ao LLM e avaliações do verificador: (a) agente único iterativo; (b) formulador + crítico + replicador (replicador executa em dados novos); (c) agente único com *self-consistency*/voto sobre propostas; (d) crítico substituído por verificador determinístico (sem LLM). Métricas congeladas + controlos negativos. Se (b) não bater (c) e (d), a conclusão é que papéis textuais não pagam — e que o “crítico” útil é código, não prosa.

---

## 8. Aprendizado com experiência, memória experimental e transferência

### Estado da arte

Três representações de experiência, com evidência decrescente de transferência:

1. **Procedimental/executável:** biblioteca de *skills* verificadas (Voyager, em Minecraft: código guardado após auto-verificação, recuperado por semelhança semântica, composto em tarefas novas). Transfere porque o artefacto é executável e foi testado — mas o ambiente tinha verificador fiável e o modelo era GPT-4.
2. **Episódica/verbal:** reflexões textuais sobre falhas guardadas e reinjetadas (Reflexion: ator + avaliador + auto-reflexão em buffer episódico; sem atualização de pesos). Ajuda em retentativas da mesma tarefa; a reflexão pode racionalizar o erro, e com modelos fracos o ganho desaparece.
3. **Conceitos abstraídos:** biblioteca de conceitos textuais evoluída a partir de hipóteses bem-sucedidas (LaSR, §5) e *buffers* de experiência pontuada (LLM-SR) — a ponte mais promissora para ciência, porque o que se guarda está ancorado em pontuações.
4. **Modelo do mundo estruturado:** estado partilhado e tipado entre agentes (Kosmos) em vez de transcrição livre — engenharia sensata, evidência ainda dos autores.

O que **não** está estabelecido: que memória textual genérica produza transferência robusta entre problemas científicos diferentes, ou que acumular notas equivalha a aprender (o modelo congelado não muda; quem “aprende” é o arquivo — o que é ótimo para auditoria, se o arquivo for validado). Memória também é vetor de envenenamento: uma lição falsa guardada contamina todas as corridas seguintes. Fonte: https://github.com/samuelschlesinger/generalist/blob/HEAD/docs/research/agent-memory/systems/research-prototypes/reflexion-voyager-expel.md

### Adaptação e custo

À vossa escala, a memória certa é provavelmente **uma tabela auditável**: hipóteses/expressões/estratégias com pontuação, domínio de validade, dados que as sustentam e data — recuperada por características do problema, não só por semelhança de texto. Custo computacional desprezível; custo epistémico é o que se mede.

### Experimento discriminante

**Transferência com memória validada vs. envenenada.** Fase A: resolver 20 sistemas de famílias F1–F4, guardando (i) nada, (ii) reflexões textuais, (iii) artefactos executáveis pontuados (expressões/estratégias/conceitos), (iv) memória deliberadamente errada mas plausível. Fase B: 20 sistemas novos, metade das mesmas famílias (perto), metade de famílias novas (longe), controlos negativos incluídos. Métrica: ganho em B por condição, e dano da memória envenenada. Se (iii) transferir e (ii) não, têm a resposta de arquitetura; se (iv) não doer, a memória não está a ser usada e qualquer “ganho” é ruído.

---

## Benchmarks de descoberta científica — o que realmente medem

| Benchmark | O que mede de facto | Não mede | Notas |
|---|---|---|---|
| **DiscoveryWorld** | Ciclo completo de investigação num mundo simulado textual: 120 tarefas, 8 temas, métricas de conclusão/processo/conhecimento explicativo. Agentes fortes: ~38% fácil, ~18% desafio; humanos cientistas ~66% conclusão. https://ar5iv.labs.arxiv.org/html/2406.06769 | Ciência real; fidelidade física | Melhor teste de “agente investigador” geral; caro de correr com APIs (milhares de US$), mas o ambiente é aberto (Apache-2.0). |
| **SRBench / LLM-SRBench** | Recuperação de equações (ajuste, complexidade, exatidão simbólica). LLM-SRBench anti-memorização: melhor ~31,5% simbólico. | Desenho experimental, novidade | O benchmark mais relevante para o vosso problema. |
| **SciCode** | Código de investigação: 80 problemas/338 subproblemas de 16 subáreas; modelos resolvem fração pequena dos problemas principais. | Descoberta; formulação do problema | Mede programação científica especificada. |
| **CORE-Bench** | Reproduzir computacionalmente resultados de artigos a partir do código/dados fornecidos (90 artigos, níveis de dificuldade). | Descoberta nova | Mede reprodutibilidade assistida — valiosa, mas é o oposto de novidade. |
| **BixBench** | Análise bioinformática exploratória em notebooks (50+ análises publicadas); fronteira ~17% resposta aberta. | Generalidade fora de bioinformática | Mede trabalho de análise realista num domínio. |
| **LAB-Bench** | Perguntas de conhecimento/raciocínio de investigação biológica prática (2 457 itens). | Execução experimental | Mede saber-fazer declarativo, não descobrir. |
| **ScienceAgentBench** | 102 tarefas de artigos, programa Python autocontido pontuado por execução/custo. | Formulação de hipóteses novas | Ponte entre código e análise. |

Tabela de apoio: https://carbonscott.github.io/literature-research/agents-in-science-workflow/findings.html e https://raw.githubusercontent.com/yuema137/scientific-eval-environments/main/topics/scientific_agents.md

Leitura conjunta: **conhecimento declarativo está perto do teto; execução especificada está a meio; investigação autónoma ponta-a-ponta e recuperação de leis sem recitação continuam fracas.** Qualquer alegação de “descoberta” apoiada só nos benchmarks da esquerda deve ser descontada. Contaminação é um risco estrutural: revisões sistemáticas encontram inflação de pontuações e nenhum método de deteção consistentemente fiável; defesa prática é dados inéditos/pós-corte e transformações, como faz o LLM-SRBench. Fonte: https://aclanthology.org/2026.gem-main.50.pdf

## Critérios: “descoberta” vs. reprodução

Da literatura e dos casos acima, uma escala operacional defensável:

1. **Reprodução:** obter resultado conhecido, com método/dados conhecidos (CORE-Bench). Valor real, novidade zero.
2. **Redescoberta:** recuperar lei/resultado conhecido sem o consultar (Feynman sem recitação). Prova capacidade do método, não novidade científica.
3. **Novo para o sistema/plataforma:** ausente da base de dados do sistema, presente na literatura (o erro do A-Lab). Não é descoberta.
4. **Candidato novo:** hipótese/construção ausente da literatura após busca séria, com previsão falsificável registada antes do teste.
5. **Descoberta estabelecida:** candidato novo **+** validação independente adequada à alegação (experimento físico, prova, construção verificável, replicação por terceiros) **+** sobrevivência a tentativas de refutação e a controlos negativos.

FunSearch/AlphaEvolve atingem 5 no seu nicho porque a construção é o certificado. Robin/Co-Scientist atingem 4→5 parcial com validação *in vitro* (não clínica). AI Scientist/Kosmos produzem sobretudo 2–4 com verificação incompleta. Para o vosso laboratório, o análogo honesto de 5 é: lei recuperada de dados cegos inéditos, que prevê dados novos OOD e se abstém onde não há lei — registado com critérios congelados.

## Matriz de comparação resumida

| Frente | Evidência de descoberta real | Ajuste a CPU pequeno | Custo típico | Risco principal | Informação do 1.º teste |
|---|---|---|---|---|---|
| 1. LLM scientist ponta-a-ponta | Fraca–média (forte só com laboratório/fronteira) | Mau à escala publicada | Alto (API/horas) | Novidade falsa, alucinação | Baixa (confunde tudo) |
| 2. Regressão simbólica | Forte em recuperação de leis | Excelente | Seg–min/problema | Fórmula errada, bom ajuste | **Alta** |
| 3. Experimentação ativa/OED | Forte (Adam; BO industrial) | Excelente | Trivial (simulação) | Modelos rivais errados | **Alta** |
| 4. Descoberta causal | Média, limitada por identificabilidade | Bom | Seg–min | Direções não identificadas afirmadas | Média-alta |
| 5. Híbrido LLM+verificador | Média-forte (LLM-SR/LaSR) | Bom (1,5–3B propositor) | Min–h/corrida | Prior enviesa; atribuição | **Alta** |
| 6. Evolução/QD de programas | Forte onde há avaliador | Bom–excelente | $10^5$–$10^6$ avaliações baratas | Goodhart do avaliador | Alta |
| 7. Multiagente textual | Fraca a orçamento igualado | Médio | Multiplicativo | Consenso errado, custo | Média (sobretudo negativa) |
| 8. Memória/transferência | Média (procedimental) / fraca (verbal) | Excelente | Desprezível | Envenenamento, falsa lição | Média-alta |

## Recomendação ordenada — experimentos mais informativos para começar

1. **Regressão simbólica vs. AIC em leis inéditas** (§2). Dias, CPU trivial, responde se busca aberta bate famílias paramétricas quando a verdade está fora da lista — com abstenção nos negativos.
2. **Desenho discriminante OED vs. grelha/aleatório/BO** (§3). Compõe com tudo o resto; se funcionar, cada medição futura vale mais. Incluir modelo “nenhum dos anteriores”.
3. **Mini LLM-SR com ablação sem LLM** (§5), incluindo leis alienígenas. É o teste decisivo sobre se um LLM pequeno especializado acrescenta algo como propositor — a pergunta que o fracasso do 0,5B deixou aberta.
4. **Evolução/MAP-Elites de estratégia experimental** (§6), mutação aleatória vs. LLM. Testa evolução onde o verificador é perfeito e o produto é um procedimento reutilizável.
5. **Causal com intervenções e abstenção** (§4). Só depois de 1–3, porque exige gerador de SCMs e métricas de identificabilidade cuidadosas.
6. **Memória validada vs. envenenada e transferência perto/longe** (§8). Barato, mas só interpretável quando já houver um sistema base que funcione (1/3/4).
7. **Multiagente a orçamento igualado** (§7). Provavelmente um resultado negativo útil; fazer uma vez, bem feito, e arquivar a questão.
8. **“Cientista” ponta-a-ponta** (§1) apenas se 3–6 mostrarem sinal; caso contrário, é a maneira mais cara de redescobrir que verificadores fracos produzem prosa confiante.

Em todos: gerador inédito selado, critérios congelados, controlos negativos com abstenção pontuada, orçamento igualado e ablação do ingrediente alegado. Sem isto, nenhum resultado — positivo ou negativo — discrimina entre as arquiteturas.

## Não foi possível verificar / questões abertas

- Números de sistemas de empresa/preprints (Kosmos; partes de Robin/Co-Scientist/AI Scientist) não têm replicação independente conhecida; são reportados como alegações dos autores.
- Licenças indicadas são as declaradas nos repositórios/páginas consultadas via índice; confirmar no repositório antes de uso redistribuído. Licença de AI Feynman e de código de LLM-SR/LaSR não foi confirmada nesta passagem.
- Custos em CPU local para modelos 1–3B quantizados dependem fortemente de hardware/runtime; as ordens de grandeza aqui são estimativas de desenho experimental, não medições.
- A literatura move-se depressa (vários sistemas citados são de 2025–2026); “estado da arte” deve ser lido com data de 2026-12-23.

## Fontes

Todas lidas via índice web em 2026-12-23 (`index`).

- FunSearch: https://www.nature.com/articles/s41586-023-06924-6
- AI Scientist, avaliação independente: https://arxiv.org/abs/2502.14297
- Kosmos: https://arxiv.org/html/2511.02824v1
- Robin: https://pmc.ncbi.nlm.nih.gov:443/articles/PMC13346116/
- Co-Scientist: https://arxiv.org/pdf/2502.18864v2.pdf
- AI Feynman: https://pmc.ncbi.nlm.nih.gov/articles/PMC7159912/
- LLM-SRBench: https://arxiv.org/html/2504.10415v2
- LLM-SR: https://arxiv.org/html/2404.18400v2
- LaSR: https://arxiv.org/html/2409.09359v2
- PySR: https://github.com/astroautomata/PySR
- gplearn: http://github.com:443/trevorstephens/gplearn
- Software de regressão simbólica (Operon etc.): https://diafunc.com/documentation/guides/symbolic-regression-software
- BoTorch: https://github.com/meta-pytorch/botorch
- causal-learn: https://github.com/py-why/causal-learn
- Predição causal invariante: https://arxiv.org/pdf/1501.01332
- MAP-Elites: https://arxiv.org/abs/1504.04909?context=cs
- pyribs: https://pypi.org/project/ribs/
- AlphaEvolve (resumo): https://thakur-nandan.github.io/learning-stack/agents/autonomy/alphaevolve/
- Multiagente, evidência cética: https://aifrontierpost.com/articles/multi-agent-systems-research/ ; https://geepity.com/2609.35875/
- DiscoveryWorld: https://ar5iv.labs.arxiv.org/html/2406.06769
- Benchmarks de agentes científicos: https://carbonscott.github.io/literature-research/agents-in-science-workflow/findings.html ; https://raw.githubusercontent.com/yuema137/scientific-eval-environments/main/topics/scientific_agents.md
- A-Lab, correção de novidade: https://scixa.com/en/article/verification-bottleneck-machine-discoveries
- Robot Scientists Adam/Eve: https://www.oecd.org/en/publications/artificial-intelligence-in-science_a8d820bd-en/full-report/component-19.html
- Memória de agentes (Reflexion/Voyager/ExpeL): https://github.com/samuelschlesinger/generalist/blob/HEAD/docs/research/agent-memory/systems/research-prototypes/reflexion-voyager-expel.md
- Modelos pequenos e matemática: https://arxiv.org/html/2505.14852v1
- Contaminação de benchmarks: https://aclanthology.org/2026.gem-main.50.pdf
