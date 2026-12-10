# Auditoria de nomenclatura frente ao IUPAC Blue Book

Data da revisão: 5 de dezembro de 2026.

## Resultado

O algoritmo **não implementa integralmente** o Blue Book. `src/modules/nomenclature.js` é um gerador e leitor local de um subconjunto de nomenclatura orgânica, com regras e limites explícitos. Portanto, nomes ou estruturas fora desse subconjunto podem resultar em `null`; o app não deve ser apresentado como capaz de nomear qualquer molécula nem de interpretar qualquer nome IUPAC.

O Blue Book consultado é *Nomenclature of Organic Chemistry: IUPAC Recommendations and Preferred Names 2013*. Esta revisão usou principalmente P-41 (ordem de senioridade), P-44 (seleção de estrutura principal) e P-51 (seleção do tipo de nomenclatura). As regras determinam uma hierarquia de decisões; cobrir alguns nomes conhecidos não equivale a cobrir essas regras por completo.

## Ampliação desta continuação

Foi acrescentada a classe de peroxóis simples (grupo `–OOH`): `peroxol` como sufixo quando é o grupo principal e `hidroperoxi` como prefixo quando um grupo mais sênior, como cetona, tem prioridade. A classe foi inserida entre tióis e aminas na ordem funcional, conforme P-41 e P-63.4.1; o sufixo preferido `peroxol` e o prefixo `hydroperoxy` constam também em P-56.1 e P-63.4.1.

Também foi acrescentada uma camada lexical de inglês para português antes do parser estrutural. Ela traduz raízes e termos comuns de cadeias, álcoois, aminas, éteres, peroxóis, carbonilas e alguns prefixos. Assim, nomes sistemáticos comuns como `ethoxyethane`, `N-ethylethanamine` e `ethaneperoxol` podem ser interpretados pelo subconjunto já suportado. Essa camada não substitui uma gramática inglesa completa do Blue Book.

Esta continuação também acrescenta peróxidos acíclicos simples `R–O–O–R′` segundo P-63.3.1(1): o grupo `R′–O–O–` é prefixado como `R′-peroxi` ao hidreto parental de `R`. O seletor usa os componentes carbônicos já considerados para éteres e ligações de enxofre; o lado subordinado é construído como um prefixo peroxi e conferido por reconstrução do grafo. A entrada aceita alguns equivalentes ingleses, incluindo `(methylperoxy)ethane`.

O suporte permanece deliberadamente limitado a peróxidos neutros em que cada oxigênio liga um grupo carbônico acíclico separado, e o substituinte orgânico pode ser descrito pelo subconjunto de alquilas aceito pelo módulo. Peróxidos cíclicos, diaril peróxidos, nomes multiplicativos como `peroxydibenzoic acid`, análogos mistos de calcogênios e os demais métodos de P-63.3 ainda não estão implementados em geral.

Foi acrescentado um caminho para hidrazidas primárias `R–C(=O)–NH–NH₂`, classificadas depois de amidas e antes de imidas, conforme P-41. Em cadeia saturada, o carbono do grupo hidrazida fica fora do hidreto parental; em ciclo, usa-se a forma carbohidrazida, segundo P-66.3.1.1. O app localiza as formas sistemáticas para português (por exemplo, `pentanohidrazida`) e aceita nomes ingleses como `pentanehydrazide`. Também reconhece os nomes retidos preferidos `formohidrazida`, `acetohidrazida` e `benzohidrazida`, além de `ciclohexanocarbohidrazida` e derivados simples de ciclohexano e benzeno.

A substituição nos dois nitrogênios usa os locantes distintos `N` para o nitrogênio ligado ao carbonilo e `N′` para o nitrogênio terminal, conforme P-66.3.3.1. O parser aceita substituintes alquila simples e nomes ingleses equivalentes; regressões cobrem substituição em `N`, em `N′` e nos dois. O escopo continua limitado a uma hidrazida neutra simples por molécula e às estruturas de alquila que o descritor local consegue representar. Hidrazidas múltiplas, outras classes de hidrazida, cadeias insaturadas ou heteroatômicas e o uso de hidrazida como prefixo em moléculas polifuncionais não são cobertos em geral.

## Imidas acíclicas secundárias

Foi acrescentada a construção de imidas acíclicas secundárias como derivados N-acil de amidas primárias, conforme P-66.1.2. O gerador reconhece dois grupos alcanoíla lineares, saturados e separados no nitrogênio; escolhe como amida parental o lado com mais carbonos e forma o outro lado como prefixo acila. Por exemplo, `CC(=O)NC(=O)C` recebe `N-etanoiletanamida`, e `CCC(=O)NC(=O)C` recebe `N-etanoilpropanamida`. São formas sistemáticas localizadas pelo vocabulário do app; o código não declara uma tradução oficial em português nem certifica cada saída como PIN.

O leitor aceita as formas inglesas usuais desse padrão, incluindo `N-acetylacetamide` e `N-ethanoylpropanamide`, reconstruindo o mesmo grafo. O gerador recusa por enquanto grupos acila ramificados, insaturados, cíclicos, substituídos ou com heteroátomos adicionais, além de imidas com nitrogênio terciário. Imidas cíclicas simples continuam seguindo o caminho de pseudocetonas heterocíclicas previsto em P-66.2.1; imidas fundidas como ftalimida ainda não são cobertas. A seleção parental para esses casos mais amplos precisa ser implementada segundo P-44, não inferida apenas pelo nome das partes.

## Sulfetos, sulfóxidos e sulfonas acíclicos

Uma regressão no reconstrutor de prefixos de enxofre impedia a ida e volta: o parser conectava o carbono do grupo ao índice do enxofre como se fosse o próprio grafo, podendo lançar exceção. Corrigi a ligação ao grafo e passei a parentizar sistematicamente os prefixos de enxofre que o Blue Book manda citar entre parênteses. O gerador agora nomeia sulfetos acíclicos simples usando grupos `sulfanyl` (P-63.2.5) e sulfóxidos/sulfonas com prefixos derivados diretamente dos nomes de ácidos sulfínicos/sulfônicos (P-63.6 e P-65.3.2.2.2), como em `(metanosulfinil)metano` e `(etanosulfonil)etano`. Quando o ácido derivado ultrapassa o vocabulário acíclico aceito pelo leitor, o gerador ainda pode usar as formas gerais `alquilsulfinil`/`alquilsulfonil`, permitidas para nomenclatura geral, sem marcá-las como PIN.

Uma segunda falha impedia combinar esses grupos com uma função de maior senioridade: as rotinas de éter e de enxofre construíam conjuntos de componentes carbônicos distintos, e a seleção parental comparava os conjuntos por identidade. Agora as ligações de enxofre reutilizam o mesmo mapa de componentes da análise principal. Com isso, cetonas e álcoois podem permanecer como sufixo principal enquanto sulfetos, sulfóxidos ou sulfonas entram como prefixos; por exemplo, `CC(=O)CCS(=O)(=O)C` → `4-(metanosulfonil)butan-2-ona`, e o exemplo de P-63.7 `2-(methanesulfonyl)ethan-1-ol` é lido e gerado como `2-(metanosulfonil)etan-1-ol`. Essa ampliação aplica a hierarquia de P-63.7 e continua limitada aos padrões acíclicos reconhecidos.

O suporte cobre os padrões neutros acíclicos com dois componentes carbônicos saturados separados pelo enxofre e zero, um ou dois oxigênios oxo. Ainda não cobre de forma geral selenóxidos/teluróxidos, sulfetos cíclicos fora dos heterociclos codificados, ligações múltiplas ou estereogênicas nos componentes, cadeias heteroatômicas nem combinações complexas com múltiplos centros de enxofre. A escolha parental ainda depende do seletor de componentes carbônicos do app; os casos em que há empate segundo P-44 precisam de regressões específicas.

## Sulfonamidas e sulfinamidas primárias

Foi acrescentado um caminho para grupos primários `–SO₂NH₂` e `–SONH₂`, usando os sufixos preselecionados `sulfonamide` e `sulfinamide` de P-66.1.1.2. Os locantes indicam o carbono do hidreto parental ao qual o enxofre está ligado. Quando uma função mais sênior, como ácido carboxílico, está presente, a sulfonamida simples é reconhecida como prefixo `sulfamoyl`, conforme P-66.1.1.4.2. Regressões cobrem `methanesulfonamide`, `butane-2-sulfinamide` e `3-sulfamoylpropanoic acid`, além da geração correspondente.

O recorte atual exige um substituinte carbônico, enxofre neutro com um ou dois oxigênios oxo e nitrogênio primário `NH₂`. Sulfonamidas N-substituídas, sulfinamidas como prefixos, análogos de Se/Te e os padrões cíclicos em que o heteroátomo faz parte do hidreto parental continuam fora deste caminho.

Também foram implementados ácidos peroxicarboxílicos simples de P-43, Tabela 4.4, e P-65.1.4.1. O grupo `–(C)O–OOH` recebe o sufixo localizado `peroxoico`; quando o carbono do grupo ácido fica fora do hidreto parental, como num anel, o sufixo é `carboperoxoico`. O conjunto de classes coloca esse ácido depois do ácido carboxílico comum. Há suporte a um ou dois grupos `peroxoico` em cadeias e a um grupo `carboperoxoico` ligado a um parental cíclico ou benzeno. A leitura também aceita exemplos ingleses como `ethaneperoxoic acid` e `cyclohexanecarboperoxoic acid`.

Quando um ácido carboxílico comum tem prioridade sobre um grupo peroxicarboxílico no fim da cadeia, o gerador representa o grupo subordinado com `hidroperoxi` e `oxo`, conforme P-65.1.4.2(2); por exemplo, `O=C(O)CC(=O)OO` recebe `ácido 3-hidroperoxi-3-oxopropanoico`. Também é reconhecido o prefixo composto `carbonoperoxoyl` de P-65.1.4.2(1) quando o grupo está como ramo de um anel ou de um carbono interno; no nome localizado, o app escreve `carbonoperoxoil`. Por exemplo, `O=C(O)c1ccccc1C(=O)OO` recebe `ácido 2-carbonoperoxoilbenzoico`, e a leitura aceita `2-carbonoperoxoylbenzoic acid` e `2-(hydroperoxycarbonyl)benzoic acid`. O leitor também aceita `5-carbonoperoxoylpentanoic acid`, mas a geração escolhe a forma PIN `ácido 6-hidroperoxi-6-oxohexanoico` para esse grupo no fim da cadeia. Ainda faltam as variações de `carboperoxoic acid` com S/Se/Te, ácidos peroxissulfônicos e outras estruturas de peróxido fora dos padrões explicitamente reconhecidos.

## Correção de nomenclatura esquelética

A geração chamava `nameSimpleAcyclicReplacement()` antes de detectar os grupos funcionais. A rotina aceitava cadeias com um único heteroátomo e podia devolver, por exemplo, `3-oxapentano` para `CCOCC` e `3-azapentano` para `CCNCC`. Isso escolhia nomenclatura de substituição esquelética acíclica fora das condições de P-51.4.1.1 e impedia que o fluxo geral nomeasse esses éteres e aminas.

Agora essa rotina só aceita o subconjunto que consegue classificar com segurança: pelo menos quatro heteroátomos esqueléticos isolados, em ligações simples, sem hidrogênios ligados ou implícitos e sem heteroátomos adjacentes. Cadeias com grupos heteroatômicos mais complexos são recusadas por essa rotina e podem seguir pelo fluxo geral. A exigência de quatro unidades e a exclusão de heteroátomos que participem do grupo característico principal seguem P-51.4.1.1; restringir a unidades isoladas é um limite deliberado da implementação, não uma regra geral do Blue Book.

## Correções de 9 de dezembro de 2026

- **Estereodescritores (P-91/P-93):** o leitor convertia o nome inteiro para minúsculas antes de ler o descritor, então `E` virava Z e `S`/`R` viravam os pseudoassimétricos `s`/`r`. Como todo nome gerado é conferido por releitura, qualquer molécula com estereoquímica resultava em `null`. Agora o descritor é lido do texto original. `E`/`Z` aceitam minúscula por não terem outro significado; `r`/`s` mantêm a distinção.
- **Benzeno com grupo principal:** o leitor agora lê fenóis e benzenaminas substituídos (`4-clorofenol`), sufixos múltiplos (`benzeno-1,2-diol`, `benzeno-1,4-diamina`) e sufixo único sem locante (`benzenotiol`). O ramo de sufixos no benzeno montava a lista de sufixos a partir das contagens e não dos sufixos, e por isso nunca funcionou.
- **Vogal eufônica (P-31.1.4.2.4):** o `a` só entra antes de terminação iniciada por consoante: `but-1-en-3-ino`, mas `hexa-1,3-dien-5-ino`.
- **Pares de sufixos terminais:** em cadeia acíclica, dois grupos `al`, `nitrila` ou `amida` só podem ocupar as duas pontas, então os locantes são omitidos: `propanodial`, `hexanodinitrila`, `but-2-enodinitrila`. O leitor continua aceitando a forma com locantes.

## Passo 2: nomes preferidos (PIN) e gramática dos prefixos (9 de dezembro de 2026)

- **Prefixos alquila (P-29.2):** `propil`, `butil` etc. para valência livre terminal; `propan-2-il` nos demais casos. A forma `propan-1-il` continua sendo lida.
- **Alcóxi (P-63.2.2.2):** formas contraídas só até butóxi (`metoxi`…`butoxi`, inclusive substituídas, como `2-metilpropoxi`); nas demais usa-se alquil + oxi (`pentiloxi`, `(propan-2-il)oxi`). A forma `pentoxi` ainda é lida.
- **Multiplicadores (P-16.3):** `di`, `tri`… para prefixos simples, com parênteses quando há locantes ou quando o nome começa por termo numérico (`di(propan-2-il)`, `tri(decil)`); `bis`, `tris`… para prefixos compostos e para evitar ambiguidade (`bis(2-metilpropil)`, `bis(sulfanil)`).
- **Marcas de agrupamento (P-16.5):** prefixos compostos entre parênteses, aninhados na ordem `{[( )]}`. Sem locantes (metano, grupo amino), todo prefixo após o primeiro vai entre parênteses (P-16.5.1.3): `bromo(cloro)(fluoro)metano`, `4-[etil(metil)amino]butan-2-ona`. Colchetes de descritores numéricos (`biciclo[2.2.1]`) não são marcas de agrupamento.
- **Uma só gramática de prefixos:** os registros globais modificados durante a geração (`registerAminoPrefix`, `registerPeroxyPrefix` e afins) foram substituídos por funções de composição e leitura simétricas (`composeAminoPrefixName`/`parseAminoPrefixName`, `alkylPrefixName`/`parseAlkylPrefixName` etc.). Prefixos desconhecidos agora geram erro em vez de serem ignorados.
- **Grupo metila (P-29.2):** um grupo de um carbono nunca leva prefixo alquila; `etilmetilamino` é lido como etil + metil, não como propil.
- **Omissão do locante do sufixo (P-14.3.4):** uma regra única para todos os sufixos com locante: `ácido metanossulfônico`, `ácido benzenossulfônico`, `N-metilciclohexanamina`. Prefixos em N não impedem a omissão.
- **Nomes retidos:** `anilina` (P-62.2.1.1.1; `benzenamina` continua sendo lido), `benzonitrila` e `-carbonitrila` para nitrilas ligadas a anel (P-66.5.1.1).
- **Aminas:** removidos `canonicalizePrincipalAmineName` e o atalho `nameSimplePrimaryAmine`; todas as aminas passam pelo fluxo geral. Aminas com N ligado a anel deixaram de exigir nome de substituinte para o anel (`N-metilanilina`).
- **Heterociclos saturados (P-41, P-44.1.1, P-31.1.4):** o grupo principal (cetona, álcool ou amina) é citado como sufixo (`oxan-4-ol`, `piperidina-3,4-diol`, `6-(hidroximetil)oxano-2,3,4,5-tetrol`); a vogal final do hidreto só é elidida antes de vogal (`pirrolidina-2,5-diona`). Se o grupo principal estiver fora do anel em maior número, a função devolve `null`.
- **Substituição esquelética (P-22.2):** nomes com "a" (`azaciclo…`) só para anéis com mais de dez membros. Piridina, furano, tiofeno, pirrol, imidazol e pirimidina passam a devolver `null` até a implementação de nomes retidos e de Hantzsch–Widman insaturados.
- **Grafia portuguesa:** o nome interno (sem acentos, verificado por releitura) é separado da grafia publicada, que dobra o s na junção (`metanossulfônico`) e acentua `carboxílico`, `sulfônico`, `sulfínico`, `fosfônico`, `aldeído` e `oíla`.

### Aminas secundárias e ésteres com substituintes (complemento do passo 2)

- **Grupos substituintes com heteroátomos:** `describeAlkyl` passou a nomear grupos alquila cujas ramificações são halogênios, hidroxi, alcóxi, amino, alquilamino ou sulfanil (`2-etoxietil`, `2-(etilamino)etil`, `clorometil`). Isso também resolveu `(clorometil)benzeno`, `(trifluorometil)benzeno` e a dopamina.
- **Escolha do parente da amina (P-62.2.2, P-44, P-45.2):** depois de anel, comprimento, insaturação e locante do sufixo, desempata por mais prefixos, locantes mais baixos e ordem alfanumérica: `N-etil-2-etoxietan-1-amina`, `2-cloro-N-(2-cloroetil)etan-1-amina`.
- **Leitura de prefixos em N:** a expressão regular restrita a alquilas foi trocada por uma leitura pela gramática de prefixos, que aceita prefixos compostos entre marcas de agrupamento (`N-(2-cloroetil)`, `N,N-bis(2-cloroetil)`).
- **Ésteres (P-65.6.3.2.1):** nomeados por nomenclatura funcional de classe, a partir do nome do ácido (`ácido X-ico` → `X-ato de` + organila): `etanoato de 2-(etilamino)etila`, `benzoato de etila` (antes `fenilmetanoato`), `ciclohexanocarboxilato de metila`. O caminho substitutivo antigo foi removido. Estereodescritores do ácido são preservados; a extração do fragmento ácido, compartilhada com os anidridos, agora renumera as referências estereoquímicas.
- **Parente mononuclear (P-14.3.4.1):** nenhum locante é citado (`fenilmetanol`, antes `fenilmetan-1-ol`).

### Escolha do hidreto parental entre componentes de carbono (P-44.1)

- As regras parciais que excluíam "carbonos auxiliares" (lado imediato de um éter, N-substituintes diretamente no componente principal etc.) foram substituídas por uma regra única: o parente é o componente de carbono com mais grupos principais (P-44.1.1), depois anel antes de cadeia (P-44.1.2.2), depois os critérios de cadeia de P-44.3 e o número de prefixos (P-45.2.1). Todo o resto é substituinte, em qualquer profundidade: `1-[2-(etilamino)etoxi]etan-1-ol`, `4-[2-(etilamino)etoxi]butan-2-ona`, `1,2-dietoxietano`, `1-(etilsulfanil)-2-metoxietano`.
- Uma amina secundária ou terciária que seria o grupo principal, mas que o módulo ainda não consegue citar como sufixo (diaminas N-substituídas), faz o nome ser recusado, em vez de aparecer como prefixo (P-41).

### Anéis como substituintes e grupos subordinados (bugs pequenos, antes do passo 3)

- Anéis em qualquer posição de um substituinte: fenil e cicloalquil, numerados a partir da valência livre (P-29.2, P-32.1), com detecção de anéis por análise de pontes. Exemplos: `ciclohexilmetanol`, `4-ciclohexilfenol`, `4-(fenilmetil)anilina`, `ácido 2-[4-(2-metilpropil)fenil]propanoico` (ibuprofeno), `1-feniletan-1-ona`.
- Anéis idênticos ligados diretamente formam um conjunto de anéis (bifenila, P-28), ainda não implementado: o nome é recusado em vez de sair errado.
- Quando o sufixo tem N substituível, o locante do carbono é citado mesmo em parente mononuclear (P-14.3.4): `1-fenilmetanamina`. A função duplicada `nameSimpleNAlkylAmine` foi removida; o fluxo geral cobre esses casos.
- Cetona exige carbono dos dois lados (P-64.1); a regra antiga, que rejeitava cetona terminal na leitura, foi trocada por essa verificação.
- Nitrila não principal: prefixo `ciano`, com o carbono fora da cadeia (P-66.5.1.2): `ácido 3-cianopropanoico`.
- Amida, haleto de acila e éster não principais com carbono na cadeia: `oxo` + `amino`/`halo`/`alcoxi` nesse carbono: `ácido 4-amino-4-oxobutanoico`, `ácido 3-etoxi-3-oxopropanoico`; asparagina e glutamina passam a ter nome.
- Prefixos derivados de nomes de compostos, gerados e lidos pelo próprio nome do composto de origem, sem tabelas por caso:
  - acilamino (P-66.1.1.4.4): nome da amida com `-amida` → `-amido` (`propanamido`, `benzamido`, `(2-metoxipropanamido)`), em qualquer profundidade (`etanoato de 2-acetamidoetila`); `acetamido` retido. Acilamino N-alquilado (`N-metilacetamido`) ainda é recusado.
  - acila (P-65.1.7): nome do ácido com `-oico` → `-oil` e `-carboxílico` → `-carbonil` (`etanoil`, `benzoil`, `ciclohexanocarbonil`).
  - aciloxi (P-65.6.3.3): acila + `oxi` (aspirina: `ácido 2-(etanoiloxi)benzoico`).
  - `oxo` em cadeias substituintes (`N-(2-oxoetil)`).
- Ésteres do ácido metanoico passam a ser reconhecidos (`metanoato de etila`).
- Prefixos de substituintes de nitrogênio e da cobertura usam todos os átomos do substituinte, não só os de carbono: paracetamol sai `N-(4-hidroxifenil)etanamida`.

## Passo 3: organização em camadas (9 de dezembro de 2026)

- O arquivo único `nomenclature.js` (3.400 linhas) foi dividido em módulos por camada em `src/modules/nomenclature/`; `nomenclature.js` ficou como ponto de entrada.
- A função substitutiva de 630 linhas virou uma sequência de etapas: percepção dos grupos → grupo principal (P-41) → hidreto parental (P-44) → numeração (P-31) → descrição do nome → escrita.
- A descrição do nome (parente, sufixo, prefixos, estereodescritores) é compartilhada: o gerador a escreve (`renderSubstitutiveName`) e o leitor reconstrói a estrutura a partir dela (`buildSubstitutiveStructure`). Um teste confere que os dois são inversos.
- Tabelas únicas, usadas pelo gerador e pelo leitor: estrutura de cada sufixo (`IUPAC_SUFFIX_STRUCTURES`), sufixos para grupo ligado a anel (`-carboxílico`, `-carbaldeído`…) e nomes retidos do benzeno (ácido benzoico, benzaldeído, benzamida, benzonitrila, benzo-hidrazida, fenol, anilina).
- O leitor trata o benzeno com grupo principal por uma regra única (antes eram seis trechos separados) e aplica a elisão do "o" final antes de sufixo iniciado por vogal (`benzenamina`, `benzenol` → fenol).
- O comportamento foi conferido contra um retrato de ~25 mil estruturas e ~12,6 mil nomes do código anterior.

## Fundação, partes E e A (10 de dezembro de 2026)

Avaliação anterior: a organização em camadas não bastava para cobrir o Blue Book inteiro. Foi proposta uma fundação em cinco partes (A: árvore de nomes; B: modelo de hidreto parental; C: modelo de grupo característico; D: leitor como gramática; E: higiene). Esta rodada fez E e o primeiro trecho de A.

- **E, higiene.** Prettier e ESLint configurados para o código da nomenclatura e seus testes. Retrato do comportamento dentro do projeto (`scripts/nomenclature-snapshot.mjs`, `tests/fixtures/`), com um teste rápido que roda em `npm test`. Os escores de numeração deixaram de usar o separador mágico `99`: cada critério de P-31.1.4 é uma lista de locantes, e os critérios são comparados em ordem (`compareNumberingKeys`). Limites com nome (`IUPAC_MAX_STEM_LENGTH`, `IUPAC_MAX_NAMED_ATOMS`, `VON_BAEYER_MAX_NUMBERING_STATES`). As tabelas de grafias deixaram de ser alteradas por outro módulo durante o carregamento: o léxico fornece a base congelada e `prefixes.js` completa e congela as suas.
- **A, árvore de prefixos.** Novo `name-tree.js`. Os prefixos substituintes do gerador passaram a ser árvores (simples, alquila, alquilideno, anel, calcogenila, amino, acila, acilóxi, acilamino), e a grafia sai de um único lugar, com as regras de P-16 (parênteses, di/bis) decididas pela estrutura: antes, o código relia o próprio texto para saber se um prefixo era composto. A descrição do nome substitutivo carrega essas árvores.
- **Comportamento:** nenhum nome mudou (retratos rápido e completo idênticos).
- **A3, leitura em árvore.** O leitor de prefixos passou a devolver árvores (`readPrefixTree`; `parsePrefixNames` devolve `{loc, prefix}`), e o montador de estruturas constrói cada tipo de nó por uma regra (`addPrefix`), com a estrutura dos prefixos simples e dos elos calcogenila em tabelas. Isso substituiu uma cascata de cerca de 200 linhas que identificava o prefixo pelo texto. As verificações de numeração do leitor (cadeia mais longa, cetona ligada a carbono) passaram a consultar o tipo do nó em vez de reler a grafia. Um teste confere que toda grafia registrada (cerca de 1.750) vira árvore e que a árvore, reescrita e relida, é a mesma.
- **Ainda por texto:** acila e acilamino continuam descritos pelo nome do ácido ou da amida de origem; viram árvores junto com a descrição de ácidos (parte C). A divisão do nome em partes (parente, sufixos, prefixos) ainda é a cascata de expressões regulares do leitor (parte D).

## Fundação, parte C: modelo de grupo característico (10 de dezembro de 2026)

- Tabela única `IUPAC_SUFFIX_FORMS` em `suffixes.js`: cada sufixo traz a classe P-41, a forma de citação (fim de cadeia, ligado ou de heteroátomo), a grafia e a regra de multiplicação, a estrutura, se o N aceita substituintes, se leva a palavra "ácido" e o nome retido do benzeno. As tabelas antigas (grafias, estruturas, sufixos com locante, sufixos ácidos, nomes retidos do benzeno) passaram a ser derivadas dela, e o reconhecimento de um sufixo pela grafia também.
- Os seis tipos `ringacid`/`polyacid`, `ringaldehyde`/`polyAldehyde`, `ringamide`, `ringNitrile`, `ringPeroxyAcid` e `ringHydrazide` viraram as formas ligadas das suas classes (`carboxylicAcid`, `carbaldehyde`, `carboxamide`, `carbonitrile`, `carboperoxoicAcid`, `carbohydrazide`). Uma única regra (P-65.1.2, P-66.1.1, P-66.5.1, P-66.6.1) escolhe a forma ligada quando o grupo está num carbono ligado a um anel ou quando há mais de dois grupos numa cadeia; antes eram sete ramos quase iguais.
- A forma ligada é escrita pela regra geral dos sufixos com locante. Isso corrigiu o bug do locante: `ácido 2-oxociclohexano-1-carboxílico`, `3-metilciclohexano-1-carbohidrazida`, `ácido 2-metilbenzeno-1-carboperoxoico` (P-14.3.4).
- Passaram a ser nomeadas, pela mesma regra: várias amidas, nitrilas e perácidos ligados a anel (`benzeno-1,2-dicarboxamida`, `benzeno-1,4-dicarbonitrila`) e mais de dois desses grupos numa cadeia (`propano-1,2,3-tricarbonitrila`).
- O leitor deixou de ter uma linha por sufixo ligado a anel: os nomes passam pelas regras gerais de sufixo com locante, e um sufixo de fim de cadeia num anel é recusado por regra.
- Pendente: a hidrazida ainda tem um tratamento próprio (o carbono da carbonila fica fora do parente); ácidos e acilas como árvores de nome.

## Expansão 4: vários anéis e conjuntos de anéis, P-44.2 e P-28 (10 de dezembro de 2026)

- Escolha do parente entre anéis e cadeias, na ordem do Blue Book: mais grupos principais (P-44.1.1); um anel antes de uma cadeia (P-44.1.2.2); entre anéis, mais anéis, mais átomos (P-44.2.1), mais ligações múltiplas e mais duplas (P-44.4.1.1). Antes, o parente precisava conter todos os grupos principais e só podia haver um anel sem grupo principal. Exemplos: `ciclohexilbenzeno`, `ciclopentilbenzeno`, `ciclohexilcicloheptano`, `4-(4-hidroxiciclohexil)fenol`, `4-(2-hidroxietil)ciclohexan-1-ol`, `(2-ciclohexiletil)benzeno`. Grupos principais fora do parente viram prefixos.
- Conjuntos de dois anéis idênticos ligados diretamente (P-28.2.1), como parente: `1,1′-bifenila`, `1,1′-bi(ciclohexano)`, `4,4′-dicloro-1,1′-bifenila`, `[1,1′-bifenil]-4-ol`, `ácido [1,1′-bifenil]-4-carboxílico`, `[1,1′-bifenil]-4,4′-diamina`. Os locantes de junção (1,1′) são sempre citados; o anel com mais grupos/menores locantes é o sem linha. Um conjunto conta seus anéis (P-44.2.1 d), então vence um anel isolado maior (`4-ciclohexil-1,1′-bifenila`).
- Como substituinte (P-29.3): `([1,1′-bifenil]-4-il)metanol`, `(4′-cloro[1,1′-bifenil]-4-il)metanol`, `ácido 2-(2-fluoro[1,1′-bifenil]-4-il)propanoico` (flurbiprofeno). Os colchetes do nome do conjunto pertencem ao nome e não contam no aninhamento de parênteses (P-16.5).
- Locantes com linha (P-14.3.5): guardados como números entre o locante e o seguinte (1 < 1′ < 2), para que conjuntos de locantes se comparem numericamente; um só formatador os escreve (`citeLocant`) e um só leitor os lê (`readLocant`).
- O modelo de hidreto parental (`parent-hydride.js`) passou a informar, além das numerações, o locante de cada posição e as ligações do esqueleto; a orientação (P-31.1.4), a descrição do nome e as numerações do leitor (`hasPreferredNumbering`) usam esse modelo em vez de laços próprios para cadeia e anel.
- Leitor: `1,1′-bifenila`, `[1,1′-bifenil]-4-ol`, `1,1′-bi(ciclohexano)`, `[1,1′-bifenil]-4-il`; em inglês `1,1'-biphenyl`, `biphenyl-4-yl`; e a forma de uso geral sem locantes (`bifenila`, `4-chlorobiphenyl`). Um conjunto é montado como a sequência de suas 2n posições e depois fechado nos dois anéis.
- Pendente: conjuntos de três ou mais anéis (terfenila, P-28.3, com locantes compostos); `bi(cicloalcano)` com sufixo ou como substituinte (a elisão do "o" antes do sufixo não está decidida aqui); conjuntos de cicloalquenos e de heterociclos (`2,2′-bipiridina`); estereodescritores num conjunto; anéis idênticos ligados por cadeia, que pedem nome multiplicativo (P-15.3: `1,1′-metilenodibenzeno` para o difenilmetano); confirmar se cicloalquenos substituídos levam o locante da dupla (`4-metilciclohex-1-eno`, hoje `4-metilciclohexeno`); cetonas entre dois anéis (`difenilmetanona`, benzofenona), que já eram recusadas.

## Expansão 3: nomes retidos de ácidos e derivados (10 de dezembro de 2026)

- Ácidos retidos como PIN (P-65.1.1.1): `ácido fórmico`, `ácido acético`, `ácido oxálico`. Junto deles, as amidas (P-66.1.1.1.2: `formamida`, `acetamida`, `oxamida`), as nitrilas (P-66.5.1.2.1: `formonitrila`, `acetonitrila`) e os aldeídos (P-66.6.1.2.1: `formaldeído`, `acetaldeído`). Cada nome retido é uma entrada da tabela de sufixos (`retainedChain`: comprimento da cadeia, número de grupos, grau de substituição permitido), lida pelo gerador e pela gramática do leitor; não há código por nome.
- Substituição: o ácido acético e seus derivados admitem qualquer prefixo, sem locantes no ácido (`ácido cloroacético`, `ácido fenilacético`, `(3-bromofenil)acetonitrila`), mas com locante na amida, cujo N também é substituível (`2-cloroacetamida`, P-14.3.4). O ácido fórmico, o formaldeído e a formonitrila não levam prefixos (P-65.1.8: `ácido clorofórmico` é recusado); a formamida e a oxamida só no N.
- Prefixos de acila (P-65.1.7.2.1): `acetil`, `formil`, `oxalil`, e os derivados deles: `acetiloxi`, `[(hidroxiacetil)oxi]`, `acetamido`, `formamido`. O nome da acilamino passou a vir da própria amida, nomeada pelas regras gerais (por isso `2-(2-hidroxiacetamido)etila`, com o locante da amida), em vez de uma troca de texto no nome da acila.
- Classe funcional: `acetato de etila`, `formato de metila` (pela regra geral -ico → -ato; no Brasil também se usa `formiato`), `anidrido acético`, `anidrido acético propanoico`.
- Haletos de acila (P-65.5.1): passaram a ser nomeados por classe funcional a partir da acila do ácido: `cloreto de acetila`, `cloreto de benzoíla`, `cloreto de ciclohexanocarbonila`, `dicloreto de butanodioíla`, `dicloreto de oxalila`, `cloreto de (2S)-2-cloropropanoíla`. Antes o haleto era um sufixo, e o nome saía com os prefixos no lugar errado (`3-cloro-cloreto de propanoíla`). Um haleto ao lado de um grupo ácido mais importante continua como prefixo (`ácido 4-cloro-4-oxobutanoico`).
- As grafias sistemáticas antigas continuam sendo lidas (`ácido etanoico`, `etanoato de etila`, `cloreto de etanoíla`, `etanodiamida`).
- Retrato rápido: 236 nomes mudaram, todos para as formas retidas acima; nenhum nome se perdeu; `ácido oxálico` passou a ser lido.
- Pendente: `ácido oxâmico` e os prefixos `oxalo`/`oxamoil`; o ácido fórmico com prefixos permitidos pelo P-65.1.8 (`ácido nitrofórmico`); perácidos e tioácidos retidos; a acetohidrazida e a formohidrazida, que ainda têm tratamento próprio; amidas N-substituídas de diácidos (`N,N′-dimetiloxamida`); nomes de classe funcional em inglês (`ethyl acetate`, `acetyl chloride`, `acetic anhydride`), que nunca foram lidos; os aminoácidos (`glicina`, P-103), hoje `ácido aminoacético`.

## Expansão 2: estereodescritores nos prefixos, P-93.5 (10 de dezembro de 2026)

- Um grupo alquila (e o alcóxi dele) passou a levar os próprios descritores, com os locantes da sua cadeia, citados antes do prefixo e incluídos nos parênteses dele: `[(1E)-prop-1-en-1-il]benzeno`, `[(1S)-1-cloroetil]benzeno`, `[(2S,3E)-pent-3-en-2-il]benzeno`, `[(1S)-1-cloroetoxi]ciclohexano`, `etanoato de (2S)-2-cloropropila`. Os descritores são calculados na molécula inteira (CIP, P-92), não no fragmento, e não contam na ordem alfanumérica (P-14.5).
- O nome substitutivo deixou de recusar centros estereogênicos fora da cadeia principal: o prefixo os descreve, e a releitura confere que todos foram descritos.
- Leitor: os descritores dentro do nome são protegidos antes da conversão para minúsculas (R/S continuam distintos de r/s, P-93.1.3). A estrutura recebe os descritores da cadeia principal e dos prefixos de uma só vez, porque as marcas E/Z de ligações vizinhas se condicionam.
- `applyIUPACStereo` foi dividido: a resolução dos locantes da cadeia principal e a aplicação a átomos e ligações, que também serve aos prefixos.
- `recognizedPrefixName` deixou de manter uma lista própria de reconhecedores e passou a usar `readPrefixTree`; o nome de éster passou a usar a visão da molécula (`createMoleculeView`) em vez de montar outra adjacência.
- Pendente: descritores em prefixos de anel (`[(1R,2S)-2-metilciclohexil]`), em prefixos de N (`N-[(1S)-1-feniletil]` funciona só como alquila) e o critério CIP de numeração para substituintes (P-31.1.4.3.4), hoje usado só na cadeia principal.

## Expansão 1: substituintes insaturados, P-32.1 (10 de dezembro de 2026)

- O nó de alquila da árvore de prefixos passou a guardar as duplas e triplas da cadeia. A grafia vem do nome do hidreto com o sufixo de valência livre "il": `etenil`, `etinil` (locantes implícitos, P-31.1.4.2.4), `prop-2-en-1-il`, `prop-1-en-2-il`, `buta-1,3-dien-1-il`, `but-1-en-3-in-1-il`. O locante da valência livre é sempre citado quando há insaturação (`prop-2-en-1-il`, não `propenil` nem `alil`).
- Alcóxi insaturado não é contraído: `eteniloxi`, `(prop-2-en-1-il)oxi` (P-63.2.2.2).
- Gerador: a cadeia de um substituinte é escolhida e numerada como a cadeia principal: comprimento, número de ligações múltiplas, número de duplas (P-44.3); depois a valência livre com o menor locante (P-29.2) e as ligações múltiplas com os menores locantes (P-31.1.4.2.4).
- Leitor: o sufixo "il" entrou na gramática de `substitutive-grammar.js` (`readFreeValenceEnding`). A leitura de uma sequência de prefixos deixou de depender de uma lista fixa de grafias: em cada posição é lida a palavra mais longa que a gramática de prefixos reconhece; a lista continua servindo às grafias já registradas.
- `parentBase` (grafia do hidreto com insaturação) foi para `lexicon.js`, usado por prefixos e nomes.
- Inglês: `ethenyl`, `ethynyl`, `prop-2-en-1-yl`.
- 140 estruturas do retrato rápido ganharam nome (substituintes insaturados em aminas, ésteres, anéis e cadeias); nenhum nome existente mudou.
- Pendente: descritores E/Z e R/S dentro de prefixos (P-93.5), como `[(1E)-prop-1-en-1-il]benzeno`; até lá, um substituinte com dupla estereogênica configurada é recusado. Substituintes alquilideno insaturados e prefixos de anéis insaturados (ciclohexenil) também ficam para depois.

## Fundação, parte D: leitor como gramática (10 de dezembro de 2026)

- Nova gramática da parte final do nome substitutivo (`substitutive-grammar.js`): radical do hidreto, insaturação (P-31.1.4.2.4), vogal de ligação, sufixo com ou sem locantes e os casos em que o locante fica implícito (P-14.3.4). Ela substituiu cerca de 30 expressões regulares, uma por combinação de terminação, e os três ramos próprios do benzeno; os nomes retidos (ácido benzoico, fenol, anilina, acetohidrazida) são entradas de uma tabela.
- A leitura de heterociclos (`oxan-4-ol`, `piperidina-3,4-diol`) usa a mesma gramática: o heterociclo é um hidreto com nome próprio, sua vogal final e posições não equivalentes.
- `parseIUPACName` passou de uma função de cerca de 520 linhas para uma lista de leitores, um por operação de nomenclatura.
- O inglês passou a traduzir as terminações insaturadas por regra (`buta-1,3-diene`, `but-3-yn-2-one`, `hepta-1,6-diyne`), que antes não eram lidas.
- Nomes novos: ácidos dicarboxílicos insaturados (`ácido but-2-enodioico`, `ácido pent-2-inodioico`), cujo nome o gerador já produzia mas o leitor não relia.
- Pendente: as leituras de classe funcional (ésteres, anidridos, haletos de acila, N-acilamidas) e a substituição esquelética ainda usam expressões próprias; os prefixos insaturados (`etenil`, `etinil`, P-32.1) não são suportados.

## Fundação, parte B: hidreto parental e percepção de anéis (10 de dezembro de 2026)

- Novo `ring-perception.js`: as ligações de anel são as que não são pontes do grafo (algoritmo de Tarjan, tempo linear; antes, uma busca por ligação). Os sistemas de anéis vêm com o posto (número de anéis, P-23.2.2), os átomos espiro (P-24.1) e, num monociclo, os átomos em ordem de anel. O critério de anel mancude (máximo de duplas não cumulativas, P-31.1.4.2.4) define o benzeno.
- Três detecções próprias de anel passaram a usar essa percepção: a escolha do parente (que antes percorria o anel e testava o benzeno à parte), o sistema de von Baeyer e o parente de uma amina; as duas últimas usavam a remoção sucessiva de pontas de cadeia, que confunde dois anéis unidos por uma cadeia com um único sistema.
- Modelo do hidreto parental (`parentHydride`, `parentNumberings`): cadeia, monociclo e benzeno são casos de um mesmo objeto, que informa as numerações que admite (cadeia: as duas pontas, P-31.1.1; monociclo: qualquer átomo como 1, nos dois sentidos). A escolha da numeração (`chooseParentNumbering`) parte delas; sistemas de numeração fixa (fundidos, von Baeyer, espiro) entram como novos tipos.
- Nenhum nome mudou nesta parte.
- Pendente: o restante do código ainda lê `isCycle`/`parentPath` do objeto do parente; migrar para o modelo à medida que novos tipos de hidreto entrarem.

### Pendências identificadas

- Ácido fosfônico como parente funcional (P-67): `ácido etilfosfônico`; hoje sai `ácido etanofosfônico`.
- Bicíclicos com grupos funcionais (cânfora); ésteres de organila cíclica (`acetato de fenila`); diaminas N-substituídas; `difenilmetanol`; nomes multiplicativos (P-15.3, `2,2′-oxidi(etan-1-ol)`); diésteres e ésteres de diácidos (P-65.6.3.2.2); grupo principal num componente que não é o parente, como prefixo `carboxi`; acilamino N-alquilado; `benzil` como prefixo (P-29.6, a confirmar).
- Omissão do locante em `eteno` substituído; nome retido `adamantano`; grafia `ciclo-hexano` (Acordo Ortográfico).

## O que o código já faz

- Mantém uma ordem de senioridade para um conjunto de grupos funcionais e aplica escolhas de cadeia e locantes em famílias específicas.
- Tem caminhos especializados para algumas cadeias acíclicas, anéis e heterociclos, além de grupos como ácidos carboxílicos e peroxicarboxílicos simples, ésteres, amidas, sulfonamidas/sulfinamidas primárias simples, hidrazidas primárias simples (incluindo carbohidrazidas monocíclicas carbocíclicas e substituição básica `N`/`N′`), nitrilas, aldeídos, cetonas, álcoois, tióis, peroxóis simples e aminas.
- Usa um registro de cobertura para conferir que átomos e ligações da estrutura foram representados.
- Depois de gerar um nome, tenta interpretá-lo e compara o grafo reconstruído com o original. Se a ida e volta não preserva a estrutura, a geração retorna `null` em vez de exibir um palpite.

Essas proteções reduzem erros silenciosos, mas não certificam que todo nome aceito ou produzido seja um PIN conforme todas as regras de seleção do Blue Book.

## Limites confirmados por inspeção do código

- **Cobertura normativa parcial:** a lista de grupos não cobre toda a tabela de classes de P-41. Há classes e famílias ausentes, incluindo radicais e íons, vários análogos de outros calcogênios e muitos derivados dos peroxóis. O suporte novo a `–OOH` limita-se a padrões neutros e simples. O Blue Book também cobre regras de parent hydrides, estereoquímica, substituintes, assemblies, phanes e outras famílias que o app não implementa de forma geral.
- **Reconhecimento de grupos incompleto:** as listas de candidatos para imidas e anidridos na geração geral continuam vazias. Caminhos especializados tratam alguns anidridos, imidas secundárias acíclicas simples e imidas cíclicas codificadas, mas não cobrem essas classes por inteiro. Sulfetos e óxidos de enxofre têm suporte acíclico limitado descrito acima; os análogos de Se/Te e outros derivados não são gerais.
- **Amidas e hidrazidas limitadas:** o caminho de enxofre cobre apenas sulfonamidas/sulfinamidas primárias simples `R–S(O)ₙ–NH₂`; substituição no nitrogênio, análogos de Se/Te e construções cíclicas não são gerais. Hidrazidas cobrem apenas um grupo primário simples `R–C(=O)–NH–NH₂` em cadeias saturadas ou carbohidrazidas monocíclicas carbocíclicas/benzeno; formas retidas formo-, aceto- e benzo-hidrazida aceitam substituição simples nos nitrogênios. Hidrazidas múltiplas, cadeias insaturadas ou heteroatômicas, outras origens ácidas e o emprego como prefixo subordinado ainda não são tratados em geral.
- **Elementos e estruturas limitados:** os prefixos de substituição esquelética acíclica cobrem O, S e N; os heterociclos especializados também se limitam a O, S e N e a tamanhos de anel codificados. Não há cobertura geral de organometálicos, coordenação, sais, estruturas com todos os elementos, polímeros ou todas as classes de compostos orgânicos.
- **Tamanhos limitados:** as raízes de cadeia vão de 1 a 20 átomos; o caminho geral recusa cadeias principais com mais de 20 carbonos, a geração geral recusa estruturas com mais de 40 carbonos, e algumas rotinas especializadas têm limites próprios de 20 átomos. A leitura de um nome é limitada a 2.000 caracteres. A verificação de equivalência limita o grafo a 360 nós e a busca a 100.000 estados.
- **PIN e idioma:** o algoritmo segue algumas escolhas de nomenclatura preferida, mas o app produz nomes localizados em português. O leitor aceita aliases ingleses comuns, sem cobrir toda a gramática inglesa. Esta revisão não certifica cada forma traduzida como um PIN publicado em inglês nem como uma tradução oficial em português.
- **Manutenção:** a lógica está concentrada em um módulo grande, com regras distribuídas por funções e gramáticas baseadas em tabelas e expressões regulares. Isso dificulta demonstrar cobertura completa e aumenta o risco de uma regra nova afetar um caso antigo.

Esses limites são conhecidos; não são exceções que devam ser contornadas com regras por molécula. Para ampliar a cobertura de forma sustentável, cada família nova precisa ser implementada conforme a hierarquia aplicável do Blue Book e acompanhada de casos de regressão de geração, leitura e equivalência estrutural.

## Verificação desta alteração

As regressões de hidrazidas cobrem formo-, acetohidrazida acíclica, pentanehydrazide, carbohidrazidas de ciclohexano e benzeno, substituição `N` e `N′`, locantes combinados, aliases ingleses e ida e volta estrutura–nome–estrutura. A suíte de nomenclatura focada passou (24 testes, 0 falhas). As regressões gerais também cobrem grupos funcionais de senioridade alta e intermediária, peroxóis/peróxidos e ácidos peroxicarboxílicos, imidas, derivados simples de enxofre, aliases ingleses e a estrutura `CC(O)CCOC(O)CC`. Nesta revisão, `npm test` passou (4 suítes, 0 falhas) e `npm run build` concluiu a geração de `index.html`.

## Referências normativas

- [Blue Book, capítulo P-4: regras de construção de nomes](https://iupac.qmul.ac.uk/BlueBook/P4.html), em especial P-41 e P-44.3.
- [Blue Book, capítulo P-5: seleção do tipo de nomenclatura](https://iupac.qmul.ac.uk/BlueBook/P5.html), em especial P-51.4.1.1–P-51.4.1.3.
- [Blue Book, capítulo P-6: grupos funcionais, P-56.1, P-63.3.1 e P-63.4.1](https://iupac.qmul.ac.uk/BlueBook/P6.html), para os prefixos peroxi, peroxóis e o prefixo hidroperoxi.
- [Blue Book, capítulo P-6: P-65.1.4.1](https://iupac.qmul.ac.uk/BlueBook/P6.html), para os sufixos `peroxoic acid` e `carboperoxoic acid`.
- [Blue Book, capítulo P-6: P-65.1.4.2](https://iupac.qmul.ac.uk/BlueBook/P6.html), para os nomes prefixais `carbonoperoxoyl` e `hydroperoxy` + `oxo` quando outra função tem maior senioridade.
- [Blue Book, capítulo P-6: P-66.1.2 e P-66.2.1](https://iupac.qmul.ac.uk/BlueBook/P6a.html), para amidas secundárias/terciárias nomeadas como derivados N-acil de amidas primárias e para imidas cíclicas como pseudocetonas heterocíclicas.
- [Blue Book, capítulo P-6: P-63.2.5 e P-63.6](https://iupac.qmul.ac.uk/BlueBook/P6.html), para sulfetos e sulfoxides/sulfones.
- [Blue Book, capítulo P-6: P-63.7](https://iupac.qmul.ac.uk/BlueBook/P6.html), para a senioridade de hidroxi compostos, grupos sulfanil e sulfinil/sulfonil em moléculas polifuncionais.
- [Blue Book, capítulo P-6: P-66.1.1.2 e P-66.1.1.4.2](https://iupac.qmul.ac.uk/BlueBook/P6a.html), para os sufixos sulfonamide/sulfinamide e o prefixo sulfamoyl.
- [Blue Book, capítulo P-6: P-41, P-66.3.1.1–P-66.3.1.2.1 e P-66.3.3.1](https://iupac.qmul.ac.uk/BlueBook/P6a.html), para a senioridade das hidrazidas, os sufixos `hydrazide`/`carbohydrazide`, os nomes retidos preferidos e os locantes de substituição `N`/`N′`.
- [Blue Book, capítulo P-6: P-65.3.2.2.2](https://iupac.qmul.ac.uk/BlueBook/P6.html), para os prefixos acila derivados de ácidos sulfínicos e sulfônicos.
