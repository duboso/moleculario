# Nomenclatura IUPAC: cobertura do Blue Book e pendências

Referência: *Nomenclature of Organic Chemistry: IUPAC Recommendations and Preferred Names 2013* (Blue Book). Meta: cobrir o Blue Book inteiro, para que toda molécula desenhada receba o seu PIN. A organização do código está em `DEVELOPMENT.md` (seção "Nomenclatura IUPAC").

## Princípios

- Só regras gerais, com a regra P citada no código; nada de regra por molécula.
- Regra não implementada → nome recusado (`null`), nunca inventado. Todo nome gerado é relido e precisa reconstruir a mesma estrutura.
- Gerador e leitor compartilham a mesma descrição do nome e as mesmas tabelas (sufixos, prefixos, nomes retidos); uma classe nova entra pelos dois lados.
- Nomes em português, localizados a partir das formas do Blue Book; o leitor também aceita parte do inglês. A saída não é certificada como tradução oficial.
- Cada mudança é conferida contra o retrato da nomenclatura (`node scripts/nomenclature-snapshot.mjs [--full]`).

## O que está implementado

### Seleção e numeração

- **Grupo principal (P-41):** ordem de senioridade das classes suportadas; grupos de outros componentes viram prefixos.
- **Hidreto parental (P-44):** mais grupos principais (P-44.1.1); anel antes de cadeia (P-44.1.2.2); entre anéis (P-44.2.1): heterociclo, com N, heteroátomo mais sênior (F > Cl > Br > I > O > S > Se > Te > N > P…), mais anéis (um conjunto conta seus anéis), mais átomos, mais heteroátomos; entre cadeias, P-44.3; depois mais ligações múltiplas e duplas (P-44.4.1) e mais prefixos (P-45.2.1). Todo o resto é substituinte, em qualquer profundidade.
- **Candidatos empatados (P-45):** pais que empatam na P-44 e na P-45.2.1 são todos numerados; vence a menor chave de locantes (P-45.2.2), depois os locantes na ordem de citação (P-45.2.3), depois o nome anterior em ordem alfanumérica, letra por letra no nome inteiro, com multiplicadores (P-45.5: `bromo` antes de `dibromo`). Prefixos no N dos sufixos contam como prefixos (P-45.2.1). Anéis que empatam até o fim são unidades idênticas: o nome é recusado (fica para a multiplicativa).
- **Numeração (P-31.1.4, P-14.4):** critérios comparados em ordem, como listas de locantes (`compareNumberingKeys`). Em anéis: heteroátomos, hidrogênio indicado, grupo principal e valências livres, hidrogênio adicionado, prefixos hidro, demais prefixos. Locantes com linha (P-14.3.5).
- **Omissão de locantes (P-14.3.4):** regra única para sufixos; parente mononuclear sem locante, exceto com sufixo de N substituível (`1-fenilmetanamina`). Cicloalqueno: locante 1 omitido só sem substituintes (`ciclo-hexeno`, mas `4-metilciclo-hex-1-eno`, P-31.1.3.1).
- **Escolha do tipo de nome (P-51):** substitutivo; multiplicativo quando preferido (P-51.3); classe funcional para ésteres, anidridos e haletos de acila; substituição esquelética acíclica só com ≥ 4 heteroátomos isolados (P-51.4.1.1; a restrição a unidades isoladas é limite da implementação).

### Hidretos parentais

- Cadeias acíclicas saturadas e insaturadas, com os termos numéricos de P-14.2.1 gerados pela regra (`henicosano`, `docosano`, `triacontano`; `i` de `icosa` elidido depois de vogal), até o limite de átomos nomeados.
- Monociclos de carbono, benzeno.
- **Von Baeyer (P-23), quando não há nome de fusão (P-52.2.4.3):** anel principal, ponte principal e pontes secundárias independentes e dependentes, escolhidos pelos critérios de P-23.2.4 e P-23.2.6.2.1–5; numeração das pontes secundárias por P-23.2.5.2, P-23.2.6.3 e P-23.2.6.4; heteroátomos por prefixos "a" com menores locantes (P-23.3.2). Os exemplos impressos do Blue Book são reencontrados a partir do esqueleto (`triciclo[5.5.1.0^3,11]tridecano`, `pentaciclo[4.2.0.0^2,5.0^3,8.0^4,7]octano`, `3,6,8-trioxabiciclo[3.2.2]nonano`). É um hidreto parental como os outros: sufixos, insaturação (P-31.1.4.2.4: `biciclo[2.2.1]hepta-2,5-dieno`; locante composto quando a ligação dupla une átomos de locantes não consecutivos, `biciclo[4.2.0]oct-1(6)-eno`, também em prefixos), prefixos e estereodescritores pelas regras gerais (`1,7,7-trimetilbiciclo[2.2.1]heptan-2-ona`, `8-metil-8-azabiciclo[3.2.1]octan-3-ol`), e substituinte (`biciclo[2.2.1]hept-5-en-2-il`, `triciclo[3.3.1.1^3,7]decan-1-il`).
- **Espiro de monociclos (P-24.2, P-31.1.5.1):** monoespiro e poliespiro, lineares e ramificados (`espiro[4.5]decano`, `dispiro[4.1.4^7.2^5]tridecano`, `trispiro[2.2.2^6.2.2^11.2^3]pentadecano`): a numeração percorre os anéis a partir de um anel terminal, com os menores locantes para os átomos espiro (P-24.2.2.1, P-24.2.3.1) e depois para os números do descritor (P-24.2.2.2); heteroátomos por prefixos "a" (P-24.2.4: `1,4-dioxaespiro[4.5]decan-8-ona`); insaturação, sufixos e prefixos pelas regras gerais (`espiro[4.5]dec-6-eno`); também como substituinte (`1,4-dioxaespiro[4.5]decan-8-il`).
- **Mononucleares (P-21.1):** borano, silano, azano, fosfano, oxidano, sulfano, selano. "Água", "amônia" e haletos de hidrogênio por nomes binários ficam fora (PIN adiado pelo Blue Book).
- **Heteromonociclos (P-22.2), 3 a 10 átomos de C, O, S, N:** saturados e mancude; nomes retidos PIN da Tabela 2.2 (furano, tiofeno, pirrol, pirazol, imidazol, piridina, piridazina, pirimidina, pirazina, pirano, tiopirano); Hantzsch–Widman (Tabela 2.5) para os demais (`1,3-oxazol`, `1,3-tiazol`); hidrogênio indicado; locantes de heteroátomos omitidos quando só há um arranjo, também nos saturados (P-22.2.2.1.4: `tetrazolidina`; `pentazolidina` é lida); elisão do "a" do multiplicador (`tetrazol`). Anel > 10 átomos: nomes com "a" (`azaciclo…`).
- **Parcialmente hidrogenados (P-31.2, P-14.7):** prefixos hidro (destacáveis, fora da ordem alfabética, logo antes do parente) e hidrogênio adicionado: `3,4-di-hidro-2H-pirano`, `piridin-2(1H)-ona`, `pirimidina-2,4(1H,3H)-diona`. Anéis saturados mantêm os nomes próprios (P-31.2.3); derivados hidrogenados do benzeno são cicloalquenos.
- **Sistemas fundidos com nomes retidos (P-25.1.1, P-25.2.1):** indeno, naftaleno, azuleno, fluoreno, antraceno, fenantreno, criseno; indol, isoindol, indazol, indolizina, pirrolizina, purina, quinolina, isoquinolina, quinolizina, cinolina, quinazolina, quinoxalina, ftalazina, pteridina, carbazol, acridina, fenazina, fenantridina, xanteno, tioxanteno. Cada um é um molde de numeração fixa (P-25.3.3, com as numerações tradicionais do antraceno, fenantreno, purina, carbazol, acridina e xanteno); as numerações admitidas são as simetrias do molde. Como parente (com sufixo, `naftalen-2-ol`, `ácido naftaleno-2-carboxílico`) e como substituinte (`naftalen-2-il`, `1H-indol-3-il`). Preferidos a von Baeyer (`deca-hidronaftaleno`, não `biciclo[4.4.0]decano`). Estereodescritores no parente, com locantes com letra (`(4aS,8aS)-8a-metilocta-hidronaftalen-2(1H)-ona`).
- **Hidrocarbonetos com nomes sistemáticos (P-25.1.2), construídos pela definição e numerados pela regra geral:** poliacenos (`tetraceno`, `pentaceno`, `hexaceno`…), polifenos (`tetrafeno`, `pentafeno`, `hexafeno`…: duas filas a 120° com um anel comum), polialenos (`pentaleno`, `heptaleno`, `octaleno`, `nonaleno`), polifenilenos (`bifenileno`, `trifenileno`) e polinaftilenos (`trinaftileno`), até o limite de átomos nomeados. A numeração gerada reproduz a das tabelas para tetraceno, pentaceno, pentaleno, heptaleno, bifenileno e trifenileno.
- **Sistemas orto e peri-fundidos com átomos internos (P-25.3.3.3):** os nomes retidos benzenoides da Tabela 2.7, construídos numa rede de hexágonos (`pireno`, `1H-fenaleno`, `perileno`, `coroneno`; também `piceno`, orto-fundido). Um átomo interno leva o locante do átomo periférico mais próximo com o número de ligações até ele como sobrescrito, o menor quando há escolha (`3a¹` e `5a¹` no pireno, `3a¹` no fenaleno), guardado como 3a + 0,001 por ligação. Como parente e substituinte, com hidrogenação (`1H-fenalen-1-ona`, `1,2,3,3a,4,5-hexa-hidropireno`, `hexadeca-hidropireno`, `1-bromopireno`); os locantes internos são lidos e citados nos prefixos hidro, nos prefixos substituintes e nos estereodescritores (`1,2,3,3a,3a¹,4,5,5a,5a¹,6,7,8,8a,10a-tetradeca-hidropireno`, `3a¹-metildodeca-hidro-1H-fenaleno`; padrão único de locante, `LOCANT_PATTERN`, em `lexicon.js`). Os demais retidos peri-fundidos da Tabela 2.7, construídos pelos anéis e numerados pela regra geral, que reproduz a numeração tradicional da periferia (o átomo interno passa a ter sobrescrito: `2a¹` no acenaftileno, antes 8b): `acenaftileno`, `fluoranteno`, `aceantrileno`, `acefenantrileno` (`4,5-di-hidroacefenantrileno`), `pleiadeno`, `rubiceno`, `ovaleno`, `pirantreno`, `s-indaceno`, `as-indaceno`. Da Tabela 2.8, numerados da mesma forma: `1H-perimidina`, `tiantreno`, `fenoxatiina`.
- **Nomes de fusão peri (P-25.3.1.3, P-25.3.8.4):** um componente anexado se funde ao seguinte por um caminho de ligações; na fusão peri (duas ou mais), o descritor cita todas as letras dos lados do componente base, sem vírgulas, e os locantes do componente anexado sem os dos seus carbonos de fusão (`nafto[2,1,8-def]quinolina`, `nafto[2,1,8-mna]acridina`, `quinolizino[4,5,6-bc]quinazolina`, `6H-pirrolo[3,2,1-de]acridina`, `ciclopenta[ij]pentaleno[2,1,6-cde]azuleno`, `benzo[3,4]pentaleno[2,1,6,5-jklm]fluoreno`, `dibenzo[cd,lm]perileno`, `7H-benzo[de]antraceno`, `benzo[ghi]fluoranteno`, `indeno[1,2,3-cd]pireno`); o benzo[a]pireno sai `benzo[pqr]tetrafeno` (o tetrafeno, com mais anéis na fila, é a base). Heteroátomos internos numerados depois da periferia (P-25.3.3.2: `1H-[1,4]oxazino[3,4,5-cd]pirrolizina`), o elemento mais sênior primeiro, depois o mais perto do menor locante periférico. Um sistema só é fundido se dois anéis nunca compartilham mais de uma ligação e as ligações de um só anel formam uma periferia (P-25.0; o `triciclo[4.4.1.1^1,5]dodecano` continua von Baeyer). Anéis de três e quatro membros como componentes quando há dois anéis de cinco ou mais (`nafto[1,8a-b]azirina`, `1H-ciclobuta[de]naftaleno`); um carbono com quatro ligações de anel não recebe ligação dupla.
- **Escolha do local da base e dos componentes (P-25.3.4.2):** entre os locais do componente base, o que não exige componentes de ordem superior, depois o de mais componentes de primeira ordem, de segunda…, depois o de mais componentes idênticos (`ciclopenta[h]indeno[2,1-f]nafto[2,3-a]azuleno`, `dibenzo[c,g]fenantreno`, `dinafto[1,2-c:2′,1′-m]piceno`); num mesmo local, os componentes anexados mais seniores, de dentro para fora (`nafto[2′,1′:3,4]fenantro[1,2-b]tiofeno`, não `dibenzo[3,4:5,6]fenantro[9,10-b]tiofeno`). Prefixos em ordem alfabética, um componente com outros anexados alfabetizado pelo prefixo inteiro (`ciclopenta[b]dibenzo[3,4:6,7]ciclo-hepta[1,2-e]piridina`), e os que só diferem nos locantes dos heteroátomos, pelos menores (`2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]piridina`).
- **Componentes idênticos (P-25.3.6):** de ordem superior, com os próprios locantes, conjuntos separados por ponto e vírgula e uma linha a mais a cada componente (`ditieno[2′,3′:3,4;2″,3″:6,7]ciclo-hepta[1,2-d]imidazol`); componentes compostos multiplicados com `bis(…)` (`bis(pirimido[5′,4′:4,5]pirrolo)[2,3-c:3′,2′-e]piridazina`, `2H,9H-bis([1,3]benzodioxolo)[4,5,6-cd:5′,6′-f]indol`; um nome benzo serve de componente anexado mesmo quando não serviria de base).
- **Multiparente (P-25.3.7):** também peri-fundido, as letras de cada parente com uma linha a mais (`antra[2,1,9-def:6,5,10-d′e′f′]di-isoquinolina`, `pirazino[2,1,6-cd:3,4,5-c′d′]dipirrolizina`, `fenantro[4,5-bcd:1,2-c′]difurano`), o parente intermediário podendo ser idêntico aos parentes (`furo[3,2-b:4,5-b′]difurano`) e o parente com locantes no nome multiplicado por `bis(…)` (`benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazol)`).
- **Fundidos como grupo central multiplicativo (P-15.3):** `2,2′-(naftaleno-2,6-di-il)di(etan-1-ol)`, `ácido 4,4′-(naftaleno-2,6-di-il)dibenzoico`, `2,2′-(deca-hidronaftaleno-4a,8a-di-il)di(etan-1-ol)`; o leitor acha o átomo de cada locante pelo hidreto construído (`parentAtomAt`, `graph-builder.js`).
- **Nomes de fusão sistemáticos de sistemas bicíclicos (P-25.2.2.4, P-25.3.1.3, P-25.3.3):** dois monociclos de cinco a dez membros, orto-fundidos, com heteroátomo (C, N, O, S) e sem nome retido. Benzeno com um heteromonociclo é um componente benzo, com os locantes dos heteroátomos do sistema fundido e o 1 no heterociclo (`1-benzofurano`, `1,3-benzoxazol`, `1H-1,3-benzimidazol`, `2H-1-benzopirano`, `2,1,3-benzotiadiazol`). Os demais têm componente base escolhido por P-25.3.1.3 (a)–(i) e descritor com a menor letra e os menores locantes do prefixo, citados no sentido das letras (`tieno[2,3-b]piridina`, `imidazo[1,2-a]piridina`, `pirido[2,3-d]pirimidina`, `[1,2,4]triazolo[4,3-a]piridina`, `5H-ciclopenta[b]piridina`); prefixos furo, tieno, pirido, imidazo… e Hantzsch–Widman com locantes entre colchetes. Dois monociclos de carbono de tamanhos diferentes: o maior como [n]anuleno (P-22.1.2, n ≥ 7), sem descritor (P-25.3.8.1: `5H-benzo[7]anuleno`, `6,7,8,9-tetra-hidro-5H-benzo[7]anuleno`, `1H-ciclopenta[8]anuleno`); prefixos `ciclo…a` de qualquer tamanho (P-25.3.2.2.1). Numeração: candidatos da orientação de dois anéis em fila e os critérios de P-25.3.3.1.2 (heteroátomos, na ordem O, S, N, carbonos de fusão, heteroátomos de fusão). Naftiridinas com nome retido. Os colchetes de descritores não contam como marcas de agrupamento.
- **Nomes de fusão de três ou mais anéis (P-25.3.1 a P-25.3.8):** sistemas orto-fundidos (sem átomos em três anéis), com ou sem heteroátomo. Numeração pela orientação (P-25.3.2.3.3: mais anéis na fila horizontal, mais no quadrante superior direito, menos no inferior esquerdo, mais acima da fila; anéis de 5, 7 e 8 membros como hexágonos distorcidos) e pelos critérios de P-25.3.3.1.2; ela reproduz a numeração de todos os nomes retidos que não têm numeração tradicional. Componente base pelos critérios (a)–(j) de P-25.3.2.4, entre monociclos ([n]anulenos), nomes próprios e nomes benzo, inclusive (g) mais anéis na fila horizontal e (j) menores locantes dos carbonos de fusão (`benzo[a]tetraceno`, `ciclo-octa[b]naftaleno`, `dibenzo[a,e][8]anuleno`); só a base mais sênior é tentada. Um nome benzo não se forma quando o benzeno pertence a um componente de nome próprio (P-25.3.5.4: `nafto[2,1-b]furano`, não `benzo[e][1]benzofurano`). Componentes anexados de primeira ordem, em ordem alfabética, multiplicados (`dibenzo[b,d]furano`, `5H-dibenzo[b,f]azepina`, `9H-pirido[3,4-b]indol`, `[1]benzofuro[2,3-b]piridina`); de ordem superior (P-25.3.4): cada componente tão sênior quanto possível, o seguinte fundido a ele, locantes com uma linha a mais por ordem, citados antes do componente a que se fundem, os de um mesmo componente em ordem alfabética do conjunto (`pirido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina`, `furo[2′,3′:4,5]pirrolo[2,3-b]imidazo[4,5-e]pirazina`, `10H-furo[3′,2′:4,5]indeno[2,1-b]piridina`); monociclo de carbono terminal só com os locantes do componente a que se funde (P-25.3.8.2: `ciclopenta[4,5]pirrolo[2,3-c]piridina`, `dibenzo[4,5:6,7]ciclo-octa[1,2-c]furano`). Os nomes de exemplo do Blue Book em P-25.3.4 são lidos e gerados de volta iguais. Multiparente (P-25.3.4.1.1: `benzo[1,2-b:4,5-b′]difurano`; base anuleno sem letras, `benzo[1,2:4,5]di[7]anuleno`). Nomes retidos acrescentados: fenantrolinas (numeração do sistema fundido, `1,10-fenantrolina`), fenotiazina, fenoxazina.
- **Heterociclos saturados com nome retido (P-22.2.1, Tabela 2.3):** pirrolidina, piperidina, pirazolidina, imidazolidina, piperazina, morfolina, tiomorfolina, numerados como os de Hantzsch–Widman (morfolina: O1, N4). O nome de Hantzsch–Widman de um anel com nome retido não é lido (`1,4-oxazinano`), como nos mancude.
- **Anéis ligados por heteroátomo de anel e grupos em nitrogênio de anel:** os anéis fora de um parente cíclico também são grupos de anel, inclusive pela valência livre num heteroátomo (`ácido 4-(piperidin-1-il)benzoico`, `2-(piperidin-1-il)piridina`). Um heteroátomo de anel ligado a uma carbonila é vizinho do esqueleto, como um carbono: leva sufixos (P-65.1.2.2: `ácido pirrolidina-1-carboxílico`; P-66.1.1.1.1.3: `piperidina-1-carboxamida`; `piperidina-1-carbonitrila`, `piperidina-1-carbaldeído`, `morfolina-4-carboxilato de etila`) e faz da N-acila uma pseudocetona (P-66.1.3: `1-(piperidin-1-il)etan-1-ona`, `di(1H-imidazol-1-il)metanona`).
- **Hidrogenação de anéis (P-31.2, P-14.7, P-58.2), regra única para fundidos e heteromonociclos:** hidrogênio indicado com os menores locantes (`1H-ciclopenta[a]naftaleno-1,2(3H)-diona`, não 3H); o composto "parente + sufixos + hidrogênio adicionado" precisa existir (`pirimidina-4,6(1H,5H)-diona`); depois o menor número de hidrogênios adicionados (`2,3-di-hidronaftaleno-1,4-diona`), o menor número de prefixos hidro, e os menores locantes do hidrogênio adicionado e dos prefixos hidro (`5,6,7,8-tetra-hidronaftalen-2(4aH)-ona`). Um sufixo num átomo de fusão leva hidrogênio adicionado (`ácido 1,3,4,5-tetra-hidronaftaleno-4a(2H)-carboxílico`). Sem ligação dupla restante, os prefixos hidro vão sem locantes (`deca-hidronaftaleno`, `hexa-hidro-1H-isoindol-1,3(2H)-diona`). Num prefixo, o hidrogênio indicado fica na valência livre quando possível (`1,3-dioxo-1,3-di-hidro-2H-isoindol-2-il`, P-66.2.2).
- **Conjuntos de dois anéis idênticos (P-28.2.1):** `1,1′-bifenila`, `1,1′-bi(ciclo-hexano)`, `2,2′-bipiridina`, `1H,1′H-2,2′-bipirrol`, como parente (com sufixo só nos carbocíclicos: `[1,1′-bifenil]-4-ol`) e como substituinte.

### Grupos característicos (sufixos e prefixos)

- Tabela única `IUPAC_SUFFIX_FORMS` (`suffixes.js`): classe P-41, forma de fim de cadeia ou ligada (`-oico`/`-carboxílico`, `-al`/`-carbaldeído`, `-amida`/`-carboxamida`, `-nitrila`/`-carbonitrila`, `-peroxoico`/`-carboperoxoico`, `-hidrazida`/`-carbohidrazida`), escolhida por regra (grupo ligado a anel ou mais grupos que pontas de cadeia).
- Classes: ácidos carboxílicos e peroxicarboxílicos, ácidos sulfônicos/sulfínicos, ésteres, anidridos, haletos de acila, amidas, hidrazidas primárias (N/N′ substituídos), imidas (secundárias acíclicas simples e cíclicas como pseudocetonas), nitrilas, aldeídos, cetonas, álcoois/fenóis, tióis, peroxóis, aminas, sulfonamidas/sulfinamidas primárias, éteres, peróxidos acíclicos, sulfetos/sulfóxidos/sulfonas acíclicos.
- Grupos subordinados: `oxo` + `amino`/`halo`/`alcoxi`/`hidroperoxi` no carbono da cadeia; num carbono fora da cadeia, `carboxi`, `alcoxicarbonil` (P-65.6.3.2.3), `carbamoil` e `(metilcarbamoil)` (P-66.1.1.4.3), `carbonocloridoil` (P-65.5.3); `ciano`, `sulfamoil`, `carbonoperoxoil`, acila, aciloxi, acilamino e acilamino N-substituído (`N-metilacetamido`, P-66.1.1.4.4).
- **Aminas e amidas com vários N (P-62.2.4, P-66.1.1.3):** todo N de amina é grupo principal; prefixos no N com locante sobrescrito (`N¹,N¹-dimetiletano-1,2-diamina`, `N³-etil-N′³-metilhexano-3,3-diamina`, `N¹,N⁵-dimetilpentanodiamida`); os locantes N contam como letras, menores que os numerais (P-14.3.5), na ordem de citação.
- **Ésteres (P-65.6.3):** o éster é o ácido como grupo principal (mesma escolha de pai e numeração), com as organilas citadas como palavras: `butanodioato de etila e metila`; locantes só quando trocar as organilas muda a estrutura (`2-metilbutanodioato de 4-etila e 1-metila`, `butano-1,1,3-tricarboxilato de 1,1-dietila e 3-metila`). Com vários ácidos, o mais sênior é o ânion; entre ácidos iguais, a organila citada é o componente álcool mais sênior (anel, N, maior, mais substituído; P-65.6.3.3.4.2); os demais ésteres são prefixos (`aciloxi`, `alcoxicarbonil`). Poliol com ácidos iguais: `diacetato de etano-1,2-di-ila` (P-65.6.3.3.3.1).
- **Nomes retidos:** ácidos fórmico, acético, oxálico e derivados (P-65.1.1.1, com as restrições de substituição de P-65.1.8); `anilina`, `fenol`, ácido benzoico, benzaldeído, benzamida, benzonitrila, benzohidrazida; `acetil`, `formil`, `oxalil`, `acetamido`.
- **Lactonas, lactamas, imidas cíclicas:** cetonas do heterociclo (`oxan-2-ona`, `pirrolidina-2,5-diona`).

### Prefixos (árvore de nomes, `name-tree.js`)

- Alquila (P-29.2: `propil` para valência terminal, `propan-2-il` nos demais), insaturados (P-32.1: `prop-2-en-1-il`, sempre com locante), alquilideno, alcóxi (contraído só até butóxi, P-63.2.2.2), arilóxi (`fenoxi`, `4-clorofenoxi`, `(piridin-2-il)oxi`), anel carbocíclico, heterocíclico (P-29.3), conjunto de anéis, amino substituído, calcogenila, acila, aciloxi, acilamino. Grupos de anel com valência livre dupla, `-ilideno` (P-29.2), com o átomo da valência sem ligação dupla de anel e o hidrogênio indicado nele quando preciso (P-31.1.4.2.4): `ciclo-hexilideno`, `piperidin-4-ilideno`, `4H-piran-4-ilideno`, `9H-fluoren-9-ilideno`, `2,3-di-hidro-1H-inden-1-ilideno`, também von Baeyer e espiro.
- Estereodescritores dentro dos prefixos de anel (P-93.5; o critério CIP de P-31.1.4.3.4 como último critério de numeração do prefixo): `3-[(2S)-1-metilpirrolidin-2-il]piridina` (nicotina), `ácido [(1S,2R)-2-metilciclo-hexil]acético`, `2-[(1S,2R,4R)-biciclo[2.2.1]heptan-2-il]etan-1-ol`; locantes de prefixo com letra (`4a-metil…`).
- Citação (P-16): `di`/`bis`, marcas de agrupamento `{[( )]}`, parênteses após o primeiro prefixo em parente sem locantes (P-16.5.1.3); ordem alfanumérica (P-14.5).

### Nomenclatura multiplicativa (P-15.3, P-51.3)

- Preferida quando: ligações do grupo central idênticas; unidades com o mesmo nome, locantes e ponto de ligação; unidades não alcanos (P-15.3.4.2); todos os grupos principais nas unidades; as unidades são o parente que a P-44 escolheria para a molécula. Vence o nome com mais unidades, depois o menor grupo central.
- Grupos centrais: tabela (`oxi`, `sulfanodi-il`, `sulfonil`, `carbonil`, `metileno`, `nitrilo`, `peroxi`…), cadeias, monociclos de carbono e heteromonociclos (`propano-1,3-di-il`, `1,4-fenileno`, `ácido 4,4′-(furano-2,5-di-il)dibenzoico`, `ácido 4,4′-(piperazina-1,4-di-il)dibenzoico`).
- Grupos centrais substituídos (`2,2-dimetilpropano-1,3-di-il`, `clorometileno`, P-29.6.2.3; `2-cloro-1,4-fenileno`) e compostos (P-15.3.1.2): `[oxibis(metileno)]`, `[etano-1,2-di-ilbis(oxi)]`, `[oxidi(etano-2,1-di-il)]`, `[1,4-fenilenobis(oxi)]`; braços de vários grupos (`2,2′-[oxibis(4,1-fenilenooxi)]di(etan-1-ol)`, `ácido 4,4′-[furano-2,5-di-ilbis(metileno)]dibenzoico`). Braços citados a partir do núcleo, com o locante do lado da unidade por último (`oxidi(tetradecane-14,1-diyl)`); `bis` para braços substituídos ou mononucleares formadores de cadeia (`methylenebis(oxy)`).
- Estereodescritores (P-93.5): os das unidades, com locantes com linha, antes do nome (`(2S,2′S)-4,4′-oxidi(butan-2-ol)`), as unidades ordenadas por R antes de S e Z antes de E (P-31.1.4.3.4); os do grupo central dentro dele (`1,1′-[(1E)-eteno-1,2-di-il]dibenzeno`); os dos prefixos das unidades dentro deles (`1,1′-oxibis{4-[(2S)-butan-2-il]benzeno}`).
- Unidades com prefixos em N (`3,3′-sulfanodi-ilbis(N,N-dimetilpropanamida)`) e valências livres no N do sufixo, com locantes N (P-15.3.2.2): `N¹,N¹′-metilenodi(benzeno-1,4-diamina)`, `N,N′-[oxidi(4,1-fenileno)]diacetamida`.
- Polióis com grupo polivalente substituído ou composto (P-65.6.3.3.3.1; P-65.6.3.3.4.2 tem `1,2-phenylenedi(propane-3,1-diyl) diacetate` como PIN): `diacetato de 2-hidroxipropano-1,3-di-ila`, `diacetato de oxidi(etano-2,1-di-ila)`, `diacetato de 1,2-fenilenodi(propano-3,1-di-ila)`; o caso assimétrico fica substitutivo (`propanodioato de bis[2-(acetiloxi)etila]`, como no Blue Book).

### Estereoquímica

- CIP (P-92); R/S, r/s, E/Z no parente (cadeia, anel, fundido) e em todos os prefixos (P-93.5), com descritores calculados na molécula inteira: cada vista da molécula guarda a fonte de descritores, e um fragmento (unidade multiplicativa) herda a da molécula. Duplas em anéis com menos de 8 átomos não recebem E/Z (P-93.5.1.4.1).

### Grafia portuguesa

- Nome interno sem acentos; grafia publicada dobra o s na junção (`metanossulfônico`), acentua `carboxílico`, `sulfônico`, `aldeído`, `oíla`.
- Hífen (Acordo Ortográfico, Base XVI) entre um multiplicador ou `ciclo` e o elemento que começa com h ou com a mesma vogal: `di-hidro`, `ciclo-hexano`, `ciclo-octano`, `di-il`, `di-ino`, `di-isoquinolina`, `tri-iodometano`, `tetra-azaciclododecano`, `bi-imidazol`; sem hífen entre vogais diferentes (`tetrail`, `dieno`) e depois de prefixos substituintes (`2-metilhexano`). Como em Rodrigues (Química Nova na Escola nº 13, 2001: `-di-il`, `-tetrail`, `-adi-ino`; Chemkeys/UNICAMP: `undeca-2,4-dieno-7,9-di-ino-1,11-diol`, `ciclo-hexano`). Os nomes são montados e lidos na forma interna, sem esses hífens (`internalSpelling`, `localizePortugueseSpelling`); as duas grafias são lidas.

## Limites técnicos

- Cadeias e anéis até 40 átomos (termos numéricos tabelados até 40); geração recusa estruturas com mais de 40 átomos; nome lido ≤ 2 000 caracteres.
- Verificação de equivalência: grafo ≤ 360 nós, busca ≤ 100 000 estados.
- Heteroátomos em anéis e na substituição esquelética: só O, S, N.
- Locantes com letra (átomos de fusão, 4a) são guardados como números (4a = 4,05; o primo soma 0,5); o locante composto de uma ligação, 1(6), como 1 + 6/1000.

## Pendências

Estado em 10/12/2026: no retrato completo, 2 804 de 25 633 estruturas ficam sem nome (2 376 acíclicas). Ordem proposta das fases:

Ordem de trabalho (decidida em 11/12/2026): primeiro todas as pendências das fases já abertas, sem começar etapa nova enquanto houver alguma; depois as etapas novas.

1. Fundidos (C): pontes (P-25.4), poli-helicenos, demais itens de C.
2. Espiro (D2): componentes policíclicos e átomo espiro comum a três anéis.
3. Estereoquímica (B): descritores r/s em anéis (P-92.5).
4. Lacunas acíclicas (A), na ordem da lista.
5. Anéis só de heteroátomos (`pentazolidina`) e os demais itens de "Anéis e conjuntos" que não dependem da D3.
6. Organização do código.
7. Dúvidas em aberto.
8. Etapa D3: conjuntos de anéis gerais (P-28.3), com unidades de qualquer tipo (fundidos, von Baeyer, espiro), locantes compostos e mais de dois anéis (`terfenila`, `2,2′-binaftaleno`), também como unidade e grupo central multiplicativo.
9. Etapa E: cargas, radicais e outros elementos.
10. Etapa F: leitura em inglês.
11. Etapas G a L (capítulos do Blue Book ainda não abertos), descritas em "Roteiro até o Blue Book completo".

### Roteiro até o Blue Book completo

Situação por capítulo do Blue Book. "Parcial" quer dizer que há partes implementadas e pendências listadas nas fases acima; "não iniciado", que o capítulo ainda não foi lido nem auditado. O primeiro passo de cada etapa nova é ler o capítulo inteiro e listar aqui as suas regras, como foi feito com P-25.

- **P-1 Regras gerais** (P-10–P-16): parcial. Feitos: termos numéricos, locantes, marcas de inclusão, operações substitutiva, multiplicativa, de classe funcional e de substituição esquelética. Faltam: operações subtrativas (`desidro`, `desoxi`, P-15.5; etapa E), aditivas (P-15.1), substituição esquelética além dos casos atuais (P-15.4), conjuntiva (P-15.6, só nomenclatura geral).
- **P-2 Hidretos parentais** (P-20–P-29): parcial. Feitos: mononucleares, cadeias, monociclos, Hantzsch–Widman, von Baeyer, espiro de monociclos, fundidos (orto, peri, multiparente), conjuntos de dois anéis, prefixos substituintes. Faltam: pontes em fundidos (P-25.4, fase C), espiro policíclico (D2), conjuntos gerais (P-28, D3), fanos (P-26, etapa G), fulerenos (P-27, etapa G), outros heteroátomos (etapa H).
- **P-3 Grupos característicos e hidrogenação** (P-30–P-35): parcial. Feitos: insaturação, hidro, hidrogênio indicado e adicionado, sufixos e prefixos das classes suportadas. Faltam os das classes pendentes (fases A e E).
- **P-4 Construção do nome** (P-41–P-46): parcial. Feitos: senioridade das classes suportadas, escolha do parente, P-45. Faltam as classes ainda não suportadas e a senioridade de ácidos de elementos (P-42) com a etapa H.
- **P-5 Escolha do PIN** (P-51–P-54): parcial. Faltam os casos de nomes retidos e de tipo de nome das classes pendentes.
- **P-6 Classes de compostos** (P-61–P-69): parcial. Feitos boa parte de P-61 a P-66. Faltam: lacunas da fase A; ácidos inorgânicos como parentes (P-67: fosfônico, fosfínico, bórico…), compostos de elementos dos grupos 13 a 16 (P-68: B, Si, Ge, Sn, P, As, Sb, Se, Te; etapa H) e organometálicos (P-69, etapa I).
- **P-7 Radicais, íons e espécies relacionadas** (P-70–P-77): não iniciado (etapa E).
- **P-8 Compostos isotopicamente modificados** (P-81–P-84): não iniciado (etapa J).
- **P-9 Configuração e conformação** (P-91–P-94): parcial. Feitos: CIP, R/S, r/s, E/Z, descritores em prefixos e unidades. Faltam: descritores auxiliares de P-92.5 (fase B), `rel`, `rac`, `cis`/`trans` relativos e outros descritores (P-93), conformação (P-94; etapa K).
- **P-10 Produtos naturais** (P-101–P-107): não iniciado, salvo a pendência dos aminoácidos (fase A). Esteroides, alcaloides e outros parentes de produtos naturais, carboidratos, aminoácidos e peptídeos, ciclitóis, nucleosídeos e nucleotídeos, lipídios (etapa L).

Etapas novas, depois da F:

- **G.** Fanos (P-26) e fulerenos (P-27).
- **H.** Elementos dos grupos 13 a 16 em cadeias e anéis, número de ligação não padrão (λ, P-14.1.3) e ácidos inorgânicos como parentes (P-67, P-68).
- **I.** Organometálicos (P-69).
- **J.** Compostos isotopicamente modificados (P-8).
- **K.** Restante de P-9: descritores relativos e conformação.
- **L.** Produtos naturais (P-10).

Fora do Blue Book, e por isso fora da meta: coordenação (Red Book), polímeros, sais como nomes de mistura.

### A. Lacunas acíclicas

- Poliéster de um poliol com ânions diferentes (P-65.6.3.3.3.2, `methylene acetate formate`): recusado; falta a grafia portuguesa do método (1).
- Ésteres multiplicativos (P-65.6.3.3.4.1, `dimethyl ethane-1,2-diyl dibutanedioate`): hoje sai o nome com prefixo aciloxi.
- Sulfonamidas N-substituídas, sulfinamida como prefixo, análogos Se/Te.
- Hidrazidas múltiplas, insaturadas (`C=CC(=O)NN` → `null`), como prefixo; acetohidrazida e formohidrazida ainda com tratamento próprio (carbono da carbonila fora do parente).
- Grupo principal num componente que não é o parente, como prefixo `carboxi` (`OC(=O)CCc1ccc(cc1)C(=O)O` → `null`): o prefixo existe, falta aceitar ácidos fora do pai.
- Ácido fosfônico como parente funcional (P-67): `ácido etilfosfônico`, hoje `ácido etanofosfônico`.
- `ácido oxâmico` e prefixos `oxalo`/`oxamoil` (hoje `ácido amino(oxo)acético`); ácido fórmico com prefixos permitidos (`ácido nitrofórmico`); perácidos e tioácidos retidos.
- Aminoácidos (`glicina`, P-103), hoje `ácido aminoacético`.
- Imidas acíclicas com acila ramificada, insaturada, cíclica ou N terciário.
- Peróxidos cíclicos, diaril, `peroxydibenzoic acid`, análogos mistos de calcogênios (P-63.3); peroxissulfônicos; carboperoxoicos de S/Se/Te.
- Sulfetos com estereo, múltiplos centros de S, Se/Te; tiocetonas e calcogênio-análogos em geral (`CC(=S)C` → `null`).
- Azobenzeno: PIN substitutivo `difenildiazeno` (P-68.3.1.3.2); diazenos não implementados.
- Omissão do locante em `eteno` substituído: sai `cloroet-1-eno`, deveria ser `cloroeteno` (P-31.1.4.2.4).
- Substituição esquelética acíclica além de heteroátomos isolados.

### B. Multiplicativa e estereoquímica

- Terfenila e conjuntos de anéis como unidade ou grupo central (D3).
- Unidades nomeadas por classe funcional (ésteres).
- Descritores de pseudoassimetria em anéis (`1,4-dimetilciclo-hexano` cis/trans, decalina): falta calcular os descritores auxiliares de P-92.5 no dígrafo da raiz (R⁰/S⁰ dos nós internos); o cálculo atual usa os descritores globais, circulares nesses casos, e recusa. O descritor do PIN da decalina deve ser r/s (a confirmar), não `(4aR,8aS)`.

### C. Sistemas fundidos (P-25)

- Pontes em sistemas fundidos (P-25.4), lidas do Blue Book, a implementar: prefixos de ponte (`epoxi`, `metano`, `etano`, `eteno`, `prop[1]eno`, `[1,2]benzeno`, `[2,3]furano`, `[2,3]epipirano`, `azano`, `sulfano`; polivalentes e compostos entre parênteses: `(metheno)`, `(epoxymethano)`), citados em ordem alfabética, os dependentes antes; locantes de ligação no início (`9,10-etanoantraceno`, `1,4:6,9-dimetano…`), os menores como conjunto e depois em ordem de citação (`1,4-epoxinaftaleno`, `5,8-epoxi-1,3-metanoantraceno`). O sistema fundido a ser ligado (P-25.4.3.4.2): mais anéis, mais átomos, menos heteroátomos, o mais sênior, menos pontes polivalentes, menos pontes dependentes e com menos átomos, mais pontes bivalentes, menores locantes das pontes, mais ligações duplas não cumulativas (`1,4-di-hidro-1,4-etanoantraceno`). Átomos de ponte numerados depois do maior locante do fundido, a partir do átomo ligado à cabeça de ponte de maior locante (P-25.4.4–5); hidrogênio indicado no início do nome todo (`9H-9,10-etanoacridina`). Hoje esses sistemas saem com nome de von Baeyer; o Blue Book não diz, nas partes lidas, qual dos dois é o PIN (P-52.2.4.3 a ler).
- Poli-helicenos (P-25.1.2.6): o PIN é `hexa-heliceno` (`hepta-heliceno`…), com orientação e numerações próprias (a numeração começa num anel terminal); `fenantro[3,4-c]fenantreno` é o nome do CAS. Hoje sai `benzo[c]nafto[1,2-g]fenantreno`. Falta a figura da numeração.
- Tetrafenileno: só aparece na lista de componentes de P-25.8.2, sem PIN nem numeração; o anel de oito com quatro fusões não cabe na rede de hexágonos. Sai von Baeyer.
- Anel de três membros peri-fundido (`ciclopropa[de]antraceno`): o ângulo de 60° no átomo comum não cabe na rede de hexágonos da numeração; recusado. Anéis de nove ou mais em sistemas de três anéis.
- Fenarsazinina e demais nomes retidos da Tabela 2.8 com outros heteroátomos; substituição N→P/As (Tabela 2.9).
- Componentes com heteroátomos além de N, O, S; anéis maiores que dez.
- Conjuntos de anéis com fundidos (`2,2′-binaftaleno`): recusado. O modelo de conjunto (`assembly` em `parent-hydride.js`) só conhece dois monociclos e uma linha; a generalização (unidades de qualquer tipo, locantes compostos de P-28.3) é a D3.
- Sistemas fundidos sem nome de fusão implementado ainda saem com nome de von Baeyer (P-52.2.4.3 prefere o de fusão).
- Leitura dos nomes em inglês (`naphthalene`, `1H-indole`): fica com a fase F.
- Limite: hidro até `icosa-hidro` (multiplicadores até 20).

### D. Espiro e pontes

- Espiro com componente policíclico (P-24.3 – P-24.7: `espiro[ciclo-hexano-1,1′-indeno]`, `2,2′-espirobi[indeno]`) e átomo espiro comum a três anéis (P-24.8).
- Heteroátomos além de O, S e N nos prefixos "a" (Si, P, Se: fase E).

### E. Cargas, radicais, outros elementos

- Íons e radicais (`C[N+](C)(C)C` → `null`); prefixo `desidro`; hidrogênio adicionado em radicais e íons.
- Se, P, Si, B em anéis; selenóis etc. (`CC[SeH]` → `null`); número de ligação não padrão (λ, P-14.1.3).
- Anéis > 10 átomos com hidrogênio indicado (P-22.2.3): sai `azacicloundeca-2,4,6,8,10-pentaeno`; o exemplo do Blue Book é `1-oxacycloundeca-2,4,6,8,10-pentaene`.
- Organometálicos, coordenação, sais, polímeros: fora do escopo atual.

### F. Leitura em inglês

- Nomes de heterociclos (`pyridine`, `2,2'-bipyridine`).
- Nomes de classe funcional (`ethyl acetate`, `acetyl chloride`, `acetic anhydride`).

### Anéis e conjuntos (transversal)

- Conjuntos de três ou mais anéis (P-28.3: terfenila, terpiridina).
- Conjuntos heterocíclicos com sufixo (`[2,2′-bipiridin]-4-ol` → `null`); `bi(cicloalcano)` com sufixo ou como substituinte.
- Anéis parcialmente hidrogenados como substituintes (`3,4-di-hidro-2H-piran-2-il`, `OCC1CCCC=C1` → `null`) e em conjuntos.
- Anéis só de heteroátomos (`N1NNNN1`, `pentazolidina`): lidos, mas a geração exige carbono no anel.
- Prefixo de anel ligado por calcogênio (`Oc1ccc(Oc2ccccc2)cc1`, fenoxi → `null`).

### Organização do código

- Leituras de classe funcional (ésteres, anidridos, haletos de acila, N-acilamidas) e substituição esquelética ainda usam expressões regulares próprias, fora de `substitutive-grammar.js`.
- Acila e acilamino ainda descritos pelo nome do ácido/amida de origem, não como árvore.
- Partes do código ainda leem `isCycle`/`parentPath` do parente; migrar para o modelo de hidreto parental à medida que novos tipos entrarem.

## Dúvidas em aberto

- Nomes benzo como componente base (P-25.3.5): implementado que um heterociclo com dois anéis de benzeno fundidos não forma nome benzo (`dibenzo[b,d]piran`, não `benzo[c][1]benzopiran`, exemplo do Blue Book) e que um benzeno que, com outro anel, forma um sistema de nome retido também não (`nafto[2,1-b]furano`). A regra geral do texto não foi lida por inteiro.

- Hidrogênio indicado em exemplos peri do Blue Book: `6H-quinolizino[3,4,5,6-ija]quinolina`, `2H,6H-quinolizino[3,4,5,6,7-defg]acridina` e `3a²H-benzo[3,4]pentaleno[2,1,6,5-jklm]fluoreno`. O app gera os mesmos nomes de fusão, mas com o hidrogênio indicado de menores locantes que a estrutura admite (`1H-`, `2H,2a¹H-`, `1H-`). No terceiro, todas as 19 posições admitem o hidrogênio indicado, então nenhuma numeração daria `3a²` como menor; no primeiro, o esqueleto é o do pireno com N interno, e só `1H` ou `2H` são possíveis. Parecem nomes herdados do CAS; a regra geral (P-31.1.4.2.4) foi mantida.

- Hidrogênio indicado num sufixo: o Blue Book dá `1H-pirrol-2,5-diona` e `2-fenil-1H-isoindol-1,3(2H)-diona` (menores locantes), mas um resumo (não confirmado no texto) dá `1,2-di-hidro-3H-indol-3-ona (not 1H-indol-3(2H)-one)`, que só segue de pôr o hidrogênio indicado no átomo do sufixo. Implementado: menores locantes para o parente; na valência livre de um prefixo (P-66.2.2, confirmado). Com isso a guanina sai `2-amino-1H-purin-6(9H)-ona` e a cafeína `1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona`.

- Grafia portuguesa de "spiro" depois de um prefixo "a": o app escreve `1,4-dioxaespiro[4.5]decano` (o nome do hidreto, `espiro[4.5]decano`, fica inteiro, como em `7-oxabiciclo[2.2.1]heptano`); lê também `dioxaspiro` e o inglês `spiro`. Confirmar com as recomendações em português.

- `benzil` como prefixo (P-29.6): o app usa `fenilmetil` (`(fenilmetil)…`); confirmar qual é o PIN.
- Elisão do "o" de `bi(cicloalcano)` antes de sufixo.

## Referências

- [P-1 a P-3: regras gerais, hidretos parentais](https://iupac.qmul.ac.uk/BlueBook/P1.html) (trocar `P1` por `P2`, `P3`).
- [P-4: construção de nomes (P-41, P-44, P-45)](https://iupac.qmul.ac.uk/BlueBook/P4.html)
- [P-5: seleção do tipo de nome (P-51)](https://iupac.qmul.ac.uk/BlueBook/P5.html)
- [P-6: classes funcionais (P-63 a P-65)](https://iupac.qmul.ac.uk/BlueBook/P6.html) e [P-66 a P-68](https://iupac.qmul.ac.uk/BlueBook/P6a.html)
- [P-9: estereoquímica](https://iupac.qmul.ac.uk/BlueBook/P9.html)
