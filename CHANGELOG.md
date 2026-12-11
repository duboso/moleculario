# Changelog

## 0.10.4

### Nomenclatura

- Hidretos mononucleares (P-21.1): `azano` (amônia), `oxidano` (água), `sulfano`, `fosfano`, `silano`, `borano`, `selano`.
- Heteromonociclos insaturados sem substituintes (P-22.2), com hidrogênio indicado:
  - nomes retidos: `1H-pirrol`, `furano`, `tiofeno`, `piridina`, `pirimidina`, `1H-imidazol`, `2H-pirano` e outros;
  - nomes de Hantzsch–Widman: `1,3-oxazol`, `1,3-tiazol`, `1H-1,2,4-triazol`, `1H-tetrazol`, `1H-azepina` e outros.
- O "a" final de um multiplicador cai antes de vogal nos nomes de Hantzsch–Widman (`1,2,4,5-tetroxano`, antes `tetraoxano`).
- Um grupo citado como sufixo precisa se ligar à cadeia principal por um único ponto: a 2-metilpiridina não é mais proposta internamente como `hexa-2,4-dien-1-imina` (o nome já era recusado na releitura).
- Heteromonociclos com substituintes e grupo principal, pelo caminho geral (P-31.1.4, P-44.2.1): `2-metilpiridina`, `piridin-3-ol`, `1H-pirrol-2-carbaldeído`, `ácido tiofeno-2-carboxílico`, `1,3-tiazol-2-amina`, `1-metil-1H-imidazol`, `N,N-dimetilpiridin-4-amina`.
- Lactonas, lactamas e imidas cíclicas como cetonas do heterociclo: `oxan-2-ona`, `pirrolidin-2-ona`, `pirrolidina-2,5-diona`.
- Prefixos heterocíclicos (P-29.3): `(furan-2-il)metanol`, `2-(piridin-2-il)etan-1-ol`, `2-(1H-pirrol-1-il)etan-1-ol`, `ácido (piperidin-1-il)acético`. A histidina e a prolina passaram a ter nome.
- A benzofenona sai como `difenilmetanona`: antes o leitor recusava toda metanona.
- O caminho antigo dos heterociclos saturados foi incorporado ao caminho geral.
- Nomenclatura multiplicativa (P-15.3), preferida quando seus critérios são atendidos (P-51.3): `1,1′-oxidibenzeno`, `1,1′-metilenodibenzeno`, `1,1′-(eteno-1,2-di-il)dibenzeno` (estilbeno), `2,2′-oxidi(etan-1-ol)`, `2,2′,2′′-nitrilotri(etan-1-ol)`, `4,4′-(propano-2,2-di-il)difenol` (bisfenol A), `ácido 4,4′-carbonildibenzoico`. Nomes em inglês também são lidos (`1,1'-methylenedibenzene`).
- 51 nomes substitutivos foram trocados pelo multiplicativo preferido (antes `2-(2-hidroxietoxi)etan-1-ol`, agora `2,2′-oxidi(etan-1-ol)`).
- A verificação de nomes não trava mais em moléculas com vários anéis benzênicos (trifenilmetano).
- Conjuntos de dois heterociclos idênticos (P-28.2.1): `2,2′-bipiridina`, `4,4′-bipiridina`, `2,2′-bitiofeno`, `1H,1′H-2,2′-bipirrol`, `4,4′-dimetil-2,2′-bipiridina`.
- Prefixos hidro e hidrogênio adicionado (P-31.2, P-14.7): `3,4-di-hidro-2H-pirano`, `1,2-di-hidropiridina`, `piridin-2(1H)-ona`, `2H-piran-2-ona`; uracila, timina e citosina passaram a ter nome (`pirimidina-2,4(1H,3H)-diona`).
- Cicloalquenos substituídos citam o locante da dupla (P-31.1.3.1): `4-metilciclohex-1-eno` (antes `4-metilciclohexeno`); o anel sem substituintes continua `ciclohexeno`.
- Fora as trocas acima (multiplicativos e cicloalquenos substituídos), nenhum nome que já era gerado mudou.

### Interface

- Os diálogos (créditos, anel personalizado) fecham com um clique no fundo escurecido, como com o Esc. Só fecham se o clique começar e terminar fora da caixa: selecionar texto e soltar o botão fora não fecha.

### Créditos e referências

- Eletronegatividade: os valores usados são os de Pauling revisados por Allred (1961), agora citado; a tabela também ordena os elementos nas fórmulas inorgânicas.
- Raios de van der Waals: B e Ca vêm de Mantina et al. (2009), agora citado; raios covalentes e de van der Waals descritos separadamente.
- Cores: a fonte é a tabela de cores do Jmol (no lugar da página do RCSB PDB); "paleta local ajustada" trocado pela descrição do único ajuste (rótulos 2D claros escurecidos).
- Blue Book: acrescentada a referência formal (Favre e Powell, RSC, 2014, com DOI), mantido o link da versão on-line.

## 0.10.3

### Nomenclatura: desempenho e robustez

- O tempo para nomear deixou de crescer exponencialmente; nenhum nome mudou.
  - Icosano: de 17,6 s para menos de 20 ms. Decaglicina: de 8,3 s para cerca de 30 ms. Cefalostatina: de 0,5 s para cerca de 0,14 s.
  - A cadeia de um substituinte só nomeia os ramos das cadeias candidatas que ainda podem vencer.
  - Os critérios de escolha da cadeia principal e da numeração são calculados uma vez por candidato.
  - Descrições de substituintes e nomes de acilaminos são reaproveitados.
  - Ésteres e haletos de acila usam a mesma vista da molécula, sem refazer a percepção estereoquímica.
  - A conferência de equivalência de grafos só examina os vizinhos de cada átomo.
- Recusas (`NomenclatureError`) separadas de defeitos: um erro inesperado não vira mais um nome ausente, e o app o registra no console.
- Teste novo: `tests/nomenclature-performance.test.mjs`.

### Interface

- O nome IUPAC é calculado num worker próprio, e não mais na thread principal: desenhar ou carregar uma estrutura grande não trava mais o editor.
  - Se a estrutura muda durante o cálculo, só o nome da estrutura atual é mostrado.
  - Uma espera acima de 200 ms mostra "calculando o nome IUPAC…".
- Os nomes digitados na busca também são lidos no worker.

### Organização do código

- `app.js` passou de 5 244 para cerca de 3 800 linhas (contadas após a formatação) e agora é formatado pelo Prettier e conferido pelo ESLint.
- Partes que saíram de `app.js`:
  - biblioteca de moléculas (`src/modules/library.js`);
  - fórmula molecular, agora com testes (`src/modules/formula.js`);
  - matrizes de rotação 3D (`math3d.js`);
  - cliente de worker (`src/modules/worker-client.js`);
  - cores dos elementos e desenho do visualizador 3D (`src/ui/`).
- Removidas as alternativas sem worker: o layout, o 3D, as vibrações e o potencial só rodam em segundo plano.
- Tabelas duplicadas unificadas: a eletronegatividade de Pauling passou para a tabela de elementos (`EL.en`), e a normalização de texto (`norm`) ficou num lugar só.
- A versão exibida no app vem de `package.json`, inserida pelo build.
- O retrato da nomenclatura importa a biblioteca, em vez de extraí-la do texto de `app.js`.
- Script novo: `scripts/ui-check.mjs`, que confere a interface num Chromium sem janela. Antes e depois da reorganização, os canvases ficaram idênticos pixel a pixel.
- Módulos antigos revisados:
  - `smiles.js`, `graph.js`, `chemistry.js`, `potential.js`, `vibrations.js` e os workers passaram para o Prettier e o ESLint, e cada um ganhou um comentário inicial;
  - Prettier e ESLint cobrem agora todo `src/`, `tests/` e `scripts/`.
- Testes novos: leitor de SMILES (átomos, anéis, kekulização, estereoquímica, erros) e química (hidrogênios implícitos, cargas).
- `doubleBondMarkAt` saiu de `math3d.js` para `bond-stereo.js`, com documentação e teste de cis/trans.
- Removidas duplicações pequenas: produtos vetorial e escalar locais em `vibrations.js` e o apelido `rnd`.
- Teste novo: o `index.html` precisa corresponder ao código de `src/` (acusa um `npm run build` esquecido). O build foi dividido em `scripts/page.mjs`, que monta a página, e `scripts/build.mjs`, que a grava.

## 0.10.2

### Layout 2D (reescrito)

- Cadeias não saem mais inclinadas: a cadeia principal fica horizontal pela sua linha média.
- O código foi dividido em módulos (`src/modules/layout2d/`), e o resultado passou a ser determinístico: sem sorteio de ordens de construção.
- Um único modelo de energia decide a posição de cada átomo, compara os desenhos alternativos e faz o refinamento final.
- Erros de leitura (cruzamento, substituinte dentro de anel, lado errado de E/Z) pesam mais que qualquer deformação.
- Cada sistema de anéis é desenhado antes, como um molde, a partir de candidatos gerados por regra:
  - construção das fusões;
  - face externa com projeção baricêntrica, para pontes e gaiolas.
- Corrigidos: quinuclidina da quinina, N-metila da morfina, tropanos, cânfora, porfina e policíclicos tortos. Cubano, prismano e adamantano ficam sem cruzamentos.
- Ramos: todos os vizinhos livres de um átomo são colocados juntos.
- Toda cadeia acíclica segue o zigue-zague, haja anel ou não. Terc-butila e CF₃ ficam em cruz.
- Orientação: cada molécula de uma mistura é orientada separadamente, alinhada à rede hexagonal. Desempates, em ordem: cadeia horizontal, desenho mais largo, carbonila à direita e para cima, heteroátomo à direita.
- Corrigido: misturas desenhavam componentes repetidos.

### Geometria 3D

- `build3d.js` foi dividido em módulos (`src/modules/geometry3d/`), com os parâmetros reunidos e uma tabela de ângulos ideais. No modo rápido, o resultado é idêntico ao anterior.
- A relaxação para por convergência medida em iterações, mantido o teto de 10 s.
  - Termina em frações de segundo, em vez de pelo menos 2 s.
  - O resultado não depende da velocidade da máquina.
- As prévias durante a relaxação não alteram mais o cálculo.

### Testes e ferramentas

- Retratos do layout 2D e da geometria 3D, que acusam qualquer mudança de desenho, com métricas de qualidade: `scripts/geometry-snapshot.mjs` e `scripts/geometry3d-snapshot.mjs`.
- Testes novos de energia, sistemas de anéis, zigue-zague e orientação.
- ESLint e Prettier passam a cobrir o layout 2D e a geometria 3D.
