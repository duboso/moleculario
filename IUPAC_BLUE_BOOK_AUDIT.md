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
- **Omissão de locantes (P-14.3.4):** regra única para sufixos; parente mononuclear sem locante, exceto com sufixo de N substituível (`1-fenilmetanamina`). Cicloalqueno: locante 1 omitido só sem substituintes (`ciclohexeno`, mas `4-metilciclohex-1-eno`, P-31.1.3.1).
- **Escolha do tipo de nome (P-51):** substitutivo; multiplicativo quando preferido (P-51.3); classe funcional para ésteres, anidridos e haletos de acila; substituição esquelética acíclica só com ≥ 4 heteroátomos isolados (P-51.4.1.1; a restrição a unidades isoladas é limite da implementação).

### Hidretos parentais

- Cadeias acíclicas saturadas e insaturadas (1 a 20 átomos).
- Monociclos de carbono, benzeno; von Baeyer (leitura e geração, sem grupos funcionais).
- **Mononucleares (P-21.1):** borano, silano, azano, fosfano, oxidano, sulfano, selano. "Água", "amônia" e haletos de hidrogênio por nomes binários ficam fora (PIN adiado pelo Blue Book).
- **Heteromonociclos (P-22.2), 3 a 10 átomos de C, O, S, N:** saturados e mancude; nomes retidos PIN da Tabela 2.2 (furano, tiofeno, pirrol, pirazol, imidazol, piridina, piridazina, pirimidina, pirazina, pirano, tiopirano); Hantzsch–Widman (Tabela 2.5) para os demais (`1,3-oxazol`, `1,3-tiazol`); hidrogênio indicado; locantes de heteroátomos omitidos quando só há um arranjo; elisão do "a" do multiplicador (`tetrazol`). Anel > 10 átomos: nomes com "a" (`azaciclo…`).
- **Parcialmente hidrogenados (P-31.2, P-14.7):** prefixos hidro (destacáveis, fora da ordem alfabética, logo antes do parente) e hidrogênio adicionado: `3,4-di-hidro-2H-pirano`, `piridin-2(1H)-ona`, `pirimidina-2,4(1H,3H)-diona`. Anéis saturados mantêm os nomes próprios (P-31.2.3); derivados hidrogenados do benzeno são cicloalquenos.
- **Conjuntos de dois anéis idênticos (P-28.2.1):** `1,1′-bifenila`, `1,1′-bi(ciclohexano)`, `2,2′-bipiridina`, `1H,1′H-2,2′-bipirrol`, como parente (com sufixo só nos carbocíclicos: `[1,1′-bifenil]-4-ol`) e como substituinte.

### Grupos característicos (sufixos e prefixos)

- Tabela única `IUPAC_SUFFIX_FORMS` (`suffixes.js`): classe P-41, forma de fim de cadeia ou ligada (`-oico`/`-carboxílico`, `-al`/`-carbaldeído`, `-amida`/`-carboxamida`, `-nitrila`/`-carbonitrila`, `-peroxoico`/`-carboperoxoico`, `-hidrazida`/`-carbohidrazida`), escolhida por regra (grupo ligado a anel ou mais grupos que pontas de cadeia).
- Classes: ácidos carboxílicos e peroxicarboxílicos, ácidos sulfônicos/sulfínicos, ésteres, anidridos, haletos de acila, amidas, hidrazidas primárias (N/N′ substituídos), imidas (secundárias acíclicas simples e cíclicas como pseudocetonas), nitrilas, aldeídos, cetonas, álcoois/fenóis, tióis, peroxóis, aminas, sulfonamidas/sulfinamidas primárias, éteres, peróxidos acíclicos, sulfetos/sulfóxidos/sulfonas acíclicos.
- Grupos subordinados: `oxo` + `amino`/`halo`/`alcoxi`/`hidroperoxi` no carbono da cadeia; num carbono fora da cadeia, `carboxi`, `alcoxicarbonil` (P-65.6.3.2.3), `carbamoil` e `(metilcarbamoil)` (P-66.1.1.4.3), `carbonocloridoil` (P-65.5.3); `ciano`, `sulfamoil`, `carbonoperoxoil`, acila, aciloxi, acilamino e acilamino N-substituído (`N-metilacetamido`, P-66.1.1.4.4).
- **Aminas e amidas com vários N (P-62.2.4, P-66.1.1.3):** todo N de amina é grupo principal; prefixos no N com locante sobrescrito (`N¹,N¹-dimetiletano-1,2-diamina`, `N³-etil-N′³-metilhexano-3,3-diamina`, `N¹,N⁵-dimetilpentanodiamida`); os locantes N contam como letras, menores que os numerais (P-14.3.5), na ordem de citação.
- **Ésteres (P-65.6.3):** o éster é o ácido como grupo principal (mesma escolha de pai e numeração), com as organilas citadas como palavras: `butanodioato de etila e metila`; locantes só quando trocar as organilas muda a estrutura (`2-metilbutanodioato de 4-etila e 1-metila`, `butano-1,1,3-tricarboxilato de 1,1-dietila e 3-metila`). Com vários ácidos, o mais sênior é o ânion; entre ácidos iguais, a organila citada é o componente álcool mais sênior (anel, N, maior, mais substituído; P-65.6.3.3.4.2); os demais ésteres são prefixos (`aciloxi`, `alcoxicarbonil`). Poliol com ácidos iguais: `diacetato de etano-1,2-di-ila` (P-65.6.3.3.3.1).
- **Nomes retidos:** ácidos fórmico, acético, oxálico e derivados (P-65.1.1.1, com as restrições de substituição de P-65.1.8); `anilina`, `fenol`, ácido benzoico, benzaldeído, benzamida, benzonitrila, benzohidrazida; `acetil`, `formil`, `oxalil`, `acetamido`.
- **Lactonas, lactamas, imidas cíclicas:** cetonas do heterociclo (`oxan-2-ona`, `pirrolidina-2,5-diona`).

### Prefixos (árvore de nomes, `name-tree.js`)

- Alquila (P-29.2: `propil` para valência terminal, `propan-2-il` nos demais), insaturados (P-32.1: `prop-2-en-1-il`, sempre com locante), alquilideno, alcóxi (contraído só até butóxi, P-63.2.2.2), arilóxi (`fenoxi`, `4-clorofenoxi`, `(piridin-2-il)oxi`), anel carbocíclico, heterocíclico (P-29.3), conjunto de anéis, amino substituído, calcogenila, acila, aciloxi, acilamino.
- Citação (P-16): `di`/`bis`, marcas de agrupamento `{[( )]}`, parênteses após o primeiro prefixo em parente sem locantes (P-16.5.1.3); ordem alfanumérica (P-14.5).

### Nomenclatura multiplicativa (P-15.3, P-51.3)

- Preferida quando: ligações do grupo central idênticas; unidades com o mesmo nome, locantes e ponto de ligação; unidades não alcanos (P-15.3.4.2); todos os grupos principais nas unidades; as unidades são o parente que a P-44 escolheria para a molécula. Vence o nome com mais unidades, depois o menor grupo central.
- Grupos centrais: tabela (`oxi`, `sulfanodi-il`, `sulfonil`, `carbonil`, `metileno`, `nitrilo`, `peroxi`…), cadeias e monociclos de carbono (`propano-1,3-di-il`, `1,4-fenileno`).
- Grupos centrais substituídos (`2,2-dimetilpropano-1,3-di-il`, `clorometileno`, P-29.6.2.3; `2-cloro-1,4-fenileno`) e compostos (P-15.3.1.2): `[oxibis(metileno)]`, `[etano-1,2-di-ilbis(oxi)]`, `[oxidi(etano-2,1-di-il)]`, `[1,4-fenilenobis(oxi)]`. Braços citados a partir do núcleo, com o locante do lado da unidade por último (`oxidi(tetradecane-14,1-diyl)`); `bis` para braços substituídos ou mononucleares formadores de cadeia (`methylenebis(oxy)`).
- Estereodescritores (P-93.5): os das unidades, com locantes com linha, antes do nome (`(2S,2′S)-4,4′-oxidi(butan-2-ol)`), as unidades ordenadas por R antes de S e Z antes de E (P-31.1.4.3.4); os do grupo central dentro dele (`1,1′-[(1E)-eteno-1,2-di-il]dibenzeno`). Estereocentros em prefixos das unidades: recusado.
- Unidades com prefixos em N (`3,3′-sulfanodi-ilbis(N,N-dimetilpropanamida)`) e valências livres no N do sufixo, com locantes N (P-15.3.2.2): `N¹,N¹′-metilenodi(benzeno-1,4-diamina)`, `N,N′-[oxidi(4,1-fenileno)]diacetamida`.
- Polióis com grupo polivalente substituído (P-65.6.3.3.3.1): `diacetato de 2-hidroxipropano-1,3-di-ila`. Grupo polivalente composto (`oxidi(etano-2,1-di-il)` num diacetato): recusado, porque a forma do Blue Book não foi confirmada.

### Estereoquímica

- CIP (P-92); R/S, r/s, E/Z na cadeia principal e nos prefixos alquila/alcóxi (P-93.5), com descritores calculados na molécula inteira. Duplas em anéis com menos de 8 átomos não recebem E/Z (P-93.5.1.4.1).

### Grafia portuguesa

- Nome interno sem acentos; grafia publicada dobra o s na junção (`metanossulfônico`), acentua `carboxílico`, `sulfônico`, `aldeído`, `oíla`; `di-hidro`, `tetra-hidro`.

## Limites técnicos

- Cadeia principal ≤ 20 carbonos; geração recusa estruturas com mais de 40 carbonos; nome lido ≤ 2 000 caracteres.
- Verificação de equivalência: grafo ≤ 360 nós, busca ≤ 100 000 estados.
- Heteroátomos em anéis e na substituição esquelética: só O, S, N.

## Pendências

Estado em 10/12/2026: no retrato completo, 2 804 de 25 633 estruturas ficam sem nome (2 376 acíclicas). Ordem proposta das fases:

### A. Lacunas acíclicas

- Poliéster de um poliol com ânions diferentes (P-65.6.3.3.3.2, `methylene acetate formate`): recusado; falta a grafia portuguesa do método (1).
- Ésteres multiplicativos (P-65.6.3.3.4.1, `dimethyl ethane-1,2-diyl dibutanedioate`): hoje sai o nome com prefixo aciloxi.
- Poliol com grupo polivalente composto (`diacetato de oxidi(etano-2,1-di-ila)`?): recusado até confirmar a forma no Blue Book; o caso perdeu o nome substitutivo `acetato de 2-[2-(acetiloxi)etoxi]etila`, que não é o PIN.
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

- Grupos centrais compostos em mais de um nível e com heterociclos (`[metilenobis(furano-5,2-di-il)]`); terfenila e conjuntos de anéis como unidade ou grupo central (fase D).
- Unidades nomeadas por classe funcional (ésteres), unidades com estereocentros em prefixos.
- Estereodescritores em prefixos de anel (`[(1R,2S)-2-metilciclohexil]`), em prefixos de N, em conjuntos de anéis; critério CIP de numeração para substituintes (P-31.1.4.3.4).

### C. Sistemas fundidos (P-25)

- Naftaleno e demais fundidos (`c1ccc2ccccc2c1` → `null`), com nomes retidos, numeração fixa e hidro (`1,2,3,4-tetra-hidronaftaleno`).
- Imidas fundidas (ftalimida).
- Entram como novos tipos do modelo de hidreto parental (`parent-hydride.js`), de numeração fixa.

### D. Espiro e pontes

- Espiro (P-24): `C1CCC2(C1)CCCC2` → `null`.
- Von Baeyer com grupos funcionais (cânfora → `null`); nome retido `adamantano` (hoje `triciclo[3.3.1.1^3,7]decano`).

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
- Prefixo de anel ligado por calcogênio (`Oc1ccc(Oc2ccccc2)cc1`, fenoxi → `null`).
- Locantes de heteroátomos omitidos também nos nomes saturados com um só arranjo (`pentazolidina`, não `1,2,3,4,5-pentazolidina`).

### Organização do código

- O leitor de heterociclos saturados (`readHeterocycleSuffix`, `ring-systems.js`) ainda é separado do leitor geral.
- Leituras de classe funcional (ésteres, anidridos, haletos de acila, N-acilamidas) e substituição esquelética ainda usam expressões regulares próprias, fora de `substitutive-grammar.js`.
- Acila e acilamino ainda descritos pelo nome do ácido/amida de origem, não como árvore.
- Partes do código ainda leem `isCycle`/`parentPath` do parente; migrar para o modelo de hidreto parental à medida que novos tipos entrarem.

## Dúvidas em aberto

- `benzil` como prefixo (P-29.6): o app usa `fenilmetil` (`(fenilmetil)…`); confirmar qual é o PIN.
- Grafia `ciclo-hexano` (Acordo Ortográfico) em vez de `ciclohexano`.
- Elisão do "o" de `bi(cicloalcano)` antes de sufixo.

## Referências

- [P-1 a P-3: regras gerais, hidretos parentais](https://iupac.qmul.ac.uk/BlueBook/P1.html) (trocar `P1` por `P2`, `P3`).
- [P-4: construção de nomes (P-41, P-44, P-45)](https://iupac.qmul.ac.uk/BlueBook/P4.html)
- [P-5: seleção do tipo de nome (P-51)](https://iupac.qmul.ac.uk/BlueBook/P5.html)
- [P-6: classes funcionais (P-63 a P-65)](https://iupac.qmul.ac.uk/BlueBook/P6.html) e [P-66 a P-68](https://iupac.qmul.ac.uk/BlueBook/P6a.html)
- [P-9: estereoquímica](https://iupac.qmul.ac.uk/BlueBook/P9.html)
