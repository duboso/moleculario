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
