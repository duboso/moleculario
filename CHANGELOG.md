# Changelog

## 0.11.2

### Créditos

- Os créditos mostram os textos completos das licenças do Moleculário e da fonte Source Serif 4.

## 0.11.1

### Interface

- Os textos da legenda do editor 2D (nome IUPAC, nome comum, fórmula e massa) têm um contorno branco de 1px, como os símbolos do desenho.
- No celular, os botões não ficam mais com um destaque leve depois do toque: o realce de mouse só vale em aparelhos com mouse.
- A prévia ao compartilhar o link mostra a captura de tela do app com a cafeína.

### Documentação

- README reescrito, com destaque para a nomenclatura IUPAC em português e um exemplo de imagem exportada.
- Guia de desenvolvimento reduzido ao que não está nos comentários do código.

## 0.11.0

### Exportação

- O menu de exportação agrupa as opções em dois submenus: 2D (SVG, PNG e PNG com legenda) e 3D (PNG e GIF).
- Nova opção "PNG com legenda": a estrutura com o nome IUPAC, o nome comum, a fórmula molecular e a massa molar, com a mesma tipografia do editor. A exportação espera o cálculo do nome.
- As imagens 2D (SVG e PNG) saem recortadas em volta da estrutura, com uma margem pequena, em vez de seguir a proporção do painel.

### Editor 2D

- Pares de elétrons livres: a opção "Pares livres", nas opções extras, mostra ou oculta os pares de cada átomo, também nas imagens exportadas. A contagem acompanha cargas e ligações.
- Símbolos, hidrogênios, cargas e pares livres têm um contorno branco de 1px, que os separa das ligações próximas; o texto do editor vazio também.
- O número de carbonos da cadeia em desenho e o ângulo livre (Shift) aparecem em negrito, sem caixa.
- A legenda da molécula perde o fundo branco.

### Interface

- As barras e os menus flutuantes do 2D e do 3D ficam opacos.
- Prévia ao compartilhar o link: imagem em PNG num endereço próprio (`assets/share.png`), no lugar do SVG embutido, que os serviços não aceitavam.

## 0.10.16

### Identidade visual

- Logo novo: o nome em minúsculas, em Source Serif 4, com o acento do á desenhado como uma ligação em cunha verde. Em telas estreitas o cabeçalho mostra só o á; favicon, ícone do iPhone e imagem de compartilhamento seguem o mesmo desenho. Sai a célula de tabela periódica do molibdênio.
- Busca como a de um dicionário: só a linha de base, com a lupa à esquerda; com o foco, a linha fica verde.
- O nome IUPAC vira o verbete do painel 2D: grande, em serifa, com o itálico do Blue Book (1*H*, *N*, *E*/*Z*, *R*/*S*), centrado no eixo das barras; embaixo, menores e na mesma linha de base, o nome comum, a fórmula e a massa.
- Fonte Source Serif 4 (SIL Open Font License) embutida na página, só o conjunto latino; a CSP passa a aceitar fontes em `data:`. Créditos atualizados.
- Destaque ao passar o mouse em verde bem claro, igual em todas as barras, menus e diálogos; o cinza de destaque sai.
- Ícones das barras com traço de 1,9px; a barra de ferramentas de cima do 2D mantém os traços finos. Os grupos dessa barra ficam separados só por espaço, sem traços.
- O botão "Nome IUPAC" das opções extras passa a se chamar "Copiar nome".

### Celular e telas estreitas

- A barra de ferramentas de cima do 2D vira duas linhas (ligações e cargas; anéis e elementos) quando o painel tem menos de 690px, inclusive no desktop com a janela estreita. Antes, botões ficavam escondidos.
- A barra de ações de baixo cresce para a esquerda quando não cabe centrada, sem passar por baixo do botão 2D/3D; o "⋯" volta a aparecer no celular.

### Nome comum

- O nome comum aparece abaixo do nome IUPAC também quando a estrutura é desenhada ou buscada pelo nome IUPAC ou pelo SMILES, e não só na busca pelo nome comum: pela biblioteca, a partir do nome IUPAC ou, para as estruturas que o app ainda não nomeia (ácido fosfórico, cloreto de sódio…), pela própria estrutura.

### Acessibilidade

- Atalhos de uma tecla só valem com o foco no painel 2D (WCAG 2.1.4); desfazer e refazer continuam valendo na página toda.
- Escape fecha as opções extras e os menus do 3D, além do de exportar, e devolve o foco ao botão.
- Foco visível no visualizador 3D (contorno verde claro sobre o fundo escuro).
- Contraste mínimo de 4,5:1 no botão do O e nos rótulos dos átomos do desenho 2D (também na exportação SVG).
- Os botões H, C, N e O têm nome acessível com a letra visível ("H, hidrogênio"); a lupa da busca recebe o foco antes do campo, na ordem em que aparece.
- Leitores de tela ouvem o nome da molécula só quando ele muda, depois de uma pausa, e não mais a faixa inteira a cada átomo desenhado.
- Movimento reduzido desliga as transições; o modo de alto contraste do sistema mostra o estado ativo com as cores de destaque do sistema.

### Repositório

- Logo e ícone em `assets/`; o guia de desenvolvimento e a auditoria do Blue Book em `docs/`.
- README com o logo (com versão para o tema escuro), link para o app publicado, captura de tela e uma seção de desenvolvimento.
- `package.json`: nome `moleculario`, descrição, licença, endereços do repositório e do site e a versão mínima do Node (22).
- Guia: nova seção com as convenções de identidade e acessibilidade da interface.

## 0.10.15

### Interface

- Paleta: tinta (`#222`, a mesma das ligações), papel branco e cinzas neutros, sem o tom esverdeado; o verde fica só no estado ativo (ferramenta, busca, chaves ligadas). As cores CPK dos elementos e as do mapa de potencial não mudam. O contorno de foco do teclado passa a ser tinta sólida de 2px.
- Grade hexagonal de guia no editor 2D, com lado igual ao comprimento de ligação e na rede de 30° + k·60° do layout; um vértice fica sobre o primeiro átomo e uma aresta segue a primeira ligação dele. Gira e dá zoom com a vista, não entra nas exportações e pode ser desligada em Opções extras › Grade hexagonal. Sai a grade de pontos do CSS, que o canvas cobria.
- Cantos arredondados em duas medidas concêntricas: 10px nas caixas flutuantes e 6px nos itens dentro delas. Os seletores de anéis e de elementos ativos deixam de ter cantos retos.
- Ícones: ligações simples, dupla e tripla desenhadas (antes eram os caracteres — = ≡), com o mesmo espaçamento entre traços; cunhas maiores; cadeia em zigue-zague; seta de Reiniciar vista com ponta simétrica; créditos com ícone de informação, que não se confunde mais com o "⋯" de opções extras.
- Visualizador 3D: o menu de exibição fica com Representação (estilo, hidrogênios, rótulos) e Vista (girar automaticamente, anaglifo); um botão novo, Propriedades, abre Medidas (ângulos, dipolos, planos de simetria) e Superfície (mapa de potencial).
- O enquadramento automático do 2D desconta a barra de ferramentas e a faixa de informação, e a molécula não fica mais atrás delas (visível no celular deitado). A exportação continua usando a área inteira.

## 0.10.14

### Editor

- Ao desenhar ligações e cadeias com o Shift apertado (ângulo livre), uma caixinha ao lado do ponteiro mostra o ângulo em graus, de 0° a 359°, no sentido anti-horário a partir da horizontal, como na tela. Na cadeia, ela fica abaixo da caixinha do número de carbonos.

### Nomenclatura (hidrazina e diazeno, P-68.3.1.2, P-68.3.1.3: início da etapa H)

- Hidrazina e diazeno como parentes (P-44.1.2: sem grupo característico principal, o N é o átomo mais sênior; um anel com N vence a cadeia): `hidrazina`, `diazeno`, `fenilhidrazina`, `1,1-dimetilhidrazina`, `propilidenohidrazina`, `di(propan-2-ilideno)hidrazina`, `(butan-2-ilideno)(ciclo-hexilideno)hidrazina`, `difenildiazeno`, `(Z)-difenildiazeno`, `(3-clorofenil)(4-clorofenil)diazeno`. Os locantes caem quando mover os prefixos não gera outro isômero (P-14.3.4.4), e o E/Z do diazeno sai sem locante.
- Prefixos `hidrazinil`, `hidrazinilideno` e `diazenil`, com os próprios substituintes: `3-hidrazinilpiridina`, `hidrazinilacetonitrila`, `1-hidrazinilmetanamina`, `ácido 2-[(propan-2-ilideno)hidrazinil]benzoico`, `ácido 3-(2-metilhidrazin-1-il)propanoico`, `ácido 4-(fenilhidrazinilideno)ciclo-hexano-1-carboxílico`, `ácido 4-(fenildiazenil)benzeno-1-sulfônico`, `2,7-bis(fenildiazenil)naftaleno-1,8-diol`.
- Leitura dos mesmos nomes, em português e em inglês (`hydrazine`, `hydrazinyl`, `diazene`).
- Continuam recusados: a hidrazina com sufixo (`ácido hidrazinacarboxílico`, `fenildiazenocarbonitrila`), os nomes multiplicativos com `hidrazina-1,2-diil`, os ácidos hidrazônicos e as amidrazonas (`butanoidrazonic acid`, `benzenocarboidrazonamida`), duas unidades N–N, outros átomos nos N (`tetrafluorohidrazina`), `-ilideno` de cadeia com prefixos (`(fenil)metilideno`).
- Correção (CIP, P-92.1.4): o E/Z de uma ligação dupla dependia de qual ligante levava a marca de direção (`/`, `\`) no SMILES. Quando a marca estava no ligante de menor prioridade, o descritor saía trocado: `F\C(Cl)=C/Br` saía `(1Z)`, e o certo é `(1E)`. Na bancada, 174 nomes passam de E para Z ou o contrário, todos agora conforme a geometria da entrada; o β-caroteno dos exemplos de P-10 passa a sair todo-*E*.
- Correção (CIP): um N neutro com um só substituente numa ligação dupla (N=N, C=N–R) tem o par livre como segundo ligante. O E/Z do diazeno passa a ser dado, e uma imina ou um anel com C=N de configuração definida deixa de sair sem o descritor (agora é recusada até que esse descritor seja escrito).
- Correção: o locante de um grupo `-ilideno` de cadeia contado do outro extremo saía uma unidade alto (`butan-3-ilideno`, e o certo é `butan-2-ilideno`); a releitura recusava esses nomes.
- Bancada: 14 838 estruturas nomeadas (+18: 19 ganhas, 1 perdida). A perdida é `O1C\C=N\CCCCCCCC1`, cujo nome antigo não tinha o E/Z do C=N (agora recusada até esse descritor ser escrito). Os 174 nomes mudados são as trocas de E/Z da correção do CIP acima.

### Nomenclatura (hidrazidas, P-66.3)

- Correção: toda hidrazida acíclica saía com um carbono a menos. O carbono do C=O ficava fora da cadeia, como se o sufixo fosse `-carbohidrazida`: `CCCCCC(=O)NN` saía `pentanohidrazida`, e o certo é `hexanohidrazida`; `NCC(=O)NN` saía `1-aminometanohidrazida`, e o certo é `2-aminoacetohidrazida`. A leitura tinha o mesmo erro. Na bancada, 22 nomes corrigidos.
- A hidrazida passa a seguir o mesmo caminho da amida: `-hidrazida` inclui o carbono do fim da cadeia, `-carbohidrazida` vale para anéis e para mais de dois grupos, e os nomes retidos são `formohidrazida`, `acetohidrazida` (com prefixos no C) e `oxalohidrazida`. Antes só se nomeava um grupo, numa cadeia saturada ou num anel carbocíclico. Agora saem também hidrazidas insaturadas (`but-3-enohidrazida`), múltiplas (`butanodi-hidrazida`, `etano-1,1,1-tricarbohidrazida`, `benzeno-1,4-dicarbohidrazida`), em heterociclos (`piridina-2-carbohidrazida`, `piperidina-1-carbohidrazida`, `9H-carbazol-9-carbohidrazida`) e em nomes multiplicativos (`4,4′-oxidibenzohidrazida`).
- Locantes N e N′ (P-66.3.3): com várias hidrazidas, vão com o locante do carbono do grupo: `N¹,N′⁴-dimetilbenzeno-1,4-dicarbohidrazida`.
- Continuam recusados (nesta parte): a hidrazida como prefixo e a acila no N′ (feitas logo abaixo), o N′-ilideno, os N em anel, as tio-hidrazidas e as hidrazono-hidrazidas.
- Bancada: 15 063 estruturas nomeadas (+225, nenhuma perdida; 22 mudadas, que são as correções acima).

### Nomenclatura (hidrazidas como prefixo, N′-acila, hidrazina com sufixo: resto de H1)

- Hidrazida como prefixo (P-66.3.2.1, P-66.3.2.2): `hidrazinacarbonil` num anel ou num carbono que não é de cadeia (`ácido 2-(hidrazinacarbonil)benzeno-1-sulfônico`, `ácido 3,5-bis(hidrazinacarbonil)benzoico`); num carbono de cadeia, `hidrazinil` e `oxo`, como a amida é `amino` e `oxo` (`ácido 3-hidrazinil-3-oxopropanoico`).
- Acila no N′ da hidrazida (P-66.3.3.3): `N′-benzoilbenzohidrazida`, `N′-acetil-N′-etil-N-metilpropanohidrazida`, `N′-formilbenzohidrazida`. Dois parentes iguais ligados pelo N do próprio sufixo não são unidades idênticas de um nome multiplicativo; por isso sai também `N-benzoilbenzamida`, antes recusada.
- Prefixos acil-hidrazido (P-66.3.2.3), com a valência livre no N′: `ácido 4-acetohidrazidobenzoico`, `ácido 4-(N-etilacetohidrazido)benzeno-1-sulfônico`, `ácido 3-formohidrazidopropanoico`; e acila no N 1 de um hidrazinil: `ácido 4-(1-acetil-2-etilhidrazin-1-il)benzoico`.
- Hidrazina como parente de um sufixo na forma ligada (P-68.3.1.2.4, P-65.2.1.2), quando ela tem todos os grupos principais (P-44.1.1, P-44.1.2): `ácido hidrazinacarboxílico`, `hidrazinacarboxamida`, `N-fenilhidrazinacarboxamida`, `2-(propan-2-ilideno)hidrazina-1-carboxamida`, `ácido hidrazina-1,2-dicarboxílico`, `hidrazinacarboxilato de etila`. Um formil na hidrazina continua sendo hidrazida (`N′-fenilformohidrazida`).
- Leitura dos mesmos nomes, em português e em inglês (`hydrazinecarbonyl`, `hydrazinecarboxamide`, `acetohydrazido`).
- Continuam recusados: duas unidades N–N (`hidrazinacarbo-hidrazida`), hidrazinacarbonil com substituintes nos N, acila no N da hidrazida, N-amino em anel, ácidos hidrazônicos e amidrazonas.
- Bancada: 15 267 estruturas nomeadas (+204, nenhuma perdida). Duas mudaram, ambas correções: um anidrido é sênior a uma hidrazida (P-41), e antes saía a hidrazida como grupo principal só porque o prefixo `hidrazinil…oxo` faltava (`anidrido acético (3E)-6-hidrazinil-6-oxohex-3-enoico`).

### Nomenclatura (prefixos nitroso, azido, isocianato e isociano, P-61)

- Prefixos que só existem como prefixo (P-61): `nitroso` (P-61.5), `azido` (P-61.4), `isocianato`, `isotiocianato`, `isosselenocianato` (P-61.8) e `isociano` (P-61.9): `1,4-dinitrosobenzeno`, `(2-azidoetil)benzeno`, `ácido 3-azidonaftaleno-2-sulfônico`, `4-azido-1-fluoro-2-nitrobenzeno`, `1-azido-4-isocianatobenzeno`, `5-isocianato-1-(isocianatometil)-1,3,3-trimetilciclo-hexano`, `1,6-di-isocianatohexano`, `ácido 3-isotiocianatopropanoico`, `ácido 4-isocianobenzoico`. O carbono de um isocianato ou isociano nunca entra no parente nem num sufixo, e os N do azido nunca formam uma hidrazina.
- As cargas do nitro, do azido e do isociano se anulam dentro do grupo: deixam de ser vistas como íons, e esses prefixos passam a valer também dentro de outro prefixo (`(4-nitrofenil)hidrazina`, `ácido 4-(nitrometil)benzoico`, `ácido 4-(azidometil)benzoico`), o que antes era recusado.
- Leitura dos mesmos nomes, em português e em inglês (`azido`, `nitroso`, `isocyanato`, `isothiocyanato`, `isocyano`).
- Bancada: 16 617 estruturas nomeadas (+1 350, nenhuma perdida): nitroso 92%, azido 89%, isocianato 91% (eram 0%). Uma mudou: com `nitrometil` nomeável, a cadeia principal passa a ser a que tem mais prefixos (P-45.2.1): `ácido 3-(metilamino)-2-(nitrometil)-3-oxopropano-1-sulfínico`.
- Continuam recusados: N-nitrosaminas (`N,N-dimethylnitrous amide`, P-61.5.2), o azido escrito como `-N⁻-N⁺≡N` (a releitura sai na forma `-N=N⁺=N⁻`, e a comparação ainda não trata as duas como iguais), cianato e tiocianato.

### Nomenclatura (ácido fosfônico, silanos, fosfanos e boranos: etapa H)

- Ácido fosfônico como parente funcional (P-67.1.1), com o grupo orgânico citado como prefixo sem locante: `ácido fosfônico`, `ácido fenilfosfônico`, `ácido (2-cloroetil)fosfônico`, `ácido (piridin-3-il)fosfônico`, `ácido [(2S)-butan-2-il]fosfônico`. Abaixo de um ácido mais sênior continua o prefixo `fosfono` (`ácido 3-fosfonopropanoico`).
- Nomes multiplicativos de ácido fosfônico (P-15.3): `ácido metilenobis(fosfônico)`, `ácido (1,4-fenileno)bis(fosfônico)`. A unidade vai entre parênteses com `bis` (P-16.9.4), porque `ácido difosfônico` é o ácido P–O–P.
- Silano, fosfano e borano como parentes quando o seu átomo é o mais sênior e não há grupo principal (P-21.1, P-44.1.2): `tetrametilsilano`, `etildi(metil)fosfano`, `butil(etil)(metil)(propil)silano`, `(1-benzofuran-2-il)fosfano`, `[2-(1,3-dioxolan-2-il)etil]tri(metil)silano`. Também como unidades multiplicativas, entre parênteses (`dissilano` é o Si₂H₆): `(propano-1,2-di-il)bis(trimetilsilano)`, `(benzeno-1,3,5-tri-il)tris(silano)`.
- Prefixos `silil`, `fosfanil` e `boranil` (P-29.3, P-68), com grupos de carbono, halogênios, hidroxi (no Si e no P) e alcoxi (no Si) no átomo: `ácido 4-sililbenzoico`, `2-(trimetilsilil)etan-1-ol`, `ácido (dimetilfosfanil)acético`, `ácido 3-(hidroxifosfanil)propanoico`, `3-(trimetoxissilil)propano-1-tiol`, `ácido [(trimetilsilil)oxi]acético`, `1-(trimetilsilil)-1H-imidazol`. O s dobra antes de `sil` (`triclorossilil`, `clorossilano`).
- Leitura dos mesmos nomes, em português e em inglês (`silane`, `phosphane`, `borane`, `phosphanyl`, `bis(phosphonic acid)`).
- Recusados, para não sair nome errado: silanol, silanamina e os ácidos fosfinoso e borônico quando seriam a classe principal (P-63.1, P-67.1, P-68.1), as pseudocetonas (`1-sililetan-1-ona`, P-64.1.2), as cadeias alternadas (`dissiloxano`, P-21.2.3.1), as cadeias Si–Si, o O ligado a P ou B no parente (ésteres de ácidos de P e B), o hidroxi no B (`di-hidroxiboranil` ou `borono`, ainda não decidido) e as cadeias com quatro heteroátomos ou mais entre os quais Si, P ou B (nomenclatura de substituição "a", P-15.4.3.2.1).
- Bancada: 17 226 estruturas nomeadas (+609 desde o item 2, nenhuma perdida). Ácido fosfônico 82% (era 10%), P-68 22% (era 15%). Uma leitura de nome inglês do Blue Book que não dava nada passou a ser recusada com mensagem: `(R)-methyl(phenyl)(propyl)phosphane` (estereodescritor num parente mononuclear, ainda não lido).

### Nomenclatura (cátions: P-73.7, acílio, nomes tradicionais)

- Escolha do parente catiônico (P-73.7): o parente tem mais centros catiônicos e, depois, o elemento mais sênior (N > P > As > Sb > O > S > Se > Te); os outros cátions viram prefixos `-iumil`: `6-(dimetilsulfaniumil)-N,N,N-trimetilhexan-1-amínio`, `[6-(dimetilsulfaniumil)hexil]tri(metil)fosfânio`. Vale para amínios e cátions mononucleares fora de anel; dois centros do mesmo elemento sênior (nome multiplicativo) continuam recusados.
- Amídio e nitrílio (P-73.1.2.1): o sufixo neutro com "-io" (`N,N,N-trimetilbenzamídio`, `acetamídio`, `ciclo-hexanocarboxamídio`, `N¹,N¹,N¹,N³,N³,N³-hexametilpropanobis(amídio)`, `benzonitrílio`, `butanobis(nitrílio)`); com amínios, o amídio é o parente quando tem ao menos tantos centros (P-73.7 (d): `3-(3-azaniumilciclopentil)propanamídio`).
- Diazônio (P-73.2.2.3): `benzenodiazônio`, `benzeno-1,4-bis(diazônio)`, `2,4-dioxopentano-3-diazônio`, `cloreto de benzenodiazônio`.
- Correção: um C≡N⁺ não é mais percebido também como imina.
- Acílio (P-73.2.3.1): o nome da acila com "-io" (`acetílio`, `benzoílio`, `ciclo-hexanocarbonílio`, `3-aminopropanoílio`, `cloreto de acetílio`), lido também em inglês (`acetylium`).
- Leitura dos nomes tradicionais aceitos na nomenclatura geral: `amônio`, `fosfônio`, `arsônio`, `oxônio`, `sulfônio`, `selenônio`, `telurônio` (P-73.1.1.1) e `benzil` (P-29.6.2.3): `brometo de benziltrifenilfosfônio` é lido e nomeado `brometo de trifenil(fenilmetil)fosfânio`.

### Nomenclatura (zwitterions, P-74.1, P-73.6: etapa E2b)

- Zwitterions com o ânion como parente e o cátion como prefixo `-iumil` (P-73.6, método 1: o nome do cátion com "-io" trocado por "-iumil"). Vale para cátions fora de anel nomeados como amínio ou cátion mononuclear, ligados só a carbono: `(N,N-dimetilmetanaminiumil)acetato`, `(2S)-2-azaniumil-3-(metilsulfanil)propanoato`, `2-azaniumiletano-1-sulfonato` e os ilídeos de P-74.2.1.1: `2-(trimetilfosfaniumil)propan-2-eto`, `3-(dimetiloxidaniumil)pentan-3-eto`, `2-[(propan-2-ilideno)oxidaniumil]propan-2-eto`. Antes, toda estrutura com ânion e cátion era recusada.
- Leitura dos mesmos nomes, em português e em inglês (`azaniumyl`, `methanaminiumyl`, `sulfaniumyl`…).
- Ordem alfabética: os locantes itálicos (`N,N-`, `O-`) de um prefixo composto não contam como letras (P-14.5.2): `1-(N,N-dimetilmetanaminiumil)-N-metilmetanamineto`.
- Leitura: um locante `N` dentro de um prefixo entre parênteses pertence a esse prefixo, não ao parente (`(2-hidroxi-N,N-dimetiletan-1-aminiumil)acetato`).
- Zwitterions com o centro catiônico no anel do parente (P-74.1.1, P-74.1.2): o `-io` vem antes do sufixo aniônico, sem elisão: `4,6-difenil-1-metilpiridin-1-io-2-carboxilato`, `N,1,4-trifenil-1H-1,2,4-triazol-4-io-3-amineto`, `1-metilpiridin-1-io-3-olato`, `1,1-dimetilpiperidin-1-io-3-eto`. Na numeração, os centros iônicos do esqueleto vêm antes dos locantes do sufixo; com os dois no esqueleto, primeiro o aniônico.
- Cátions de anel com um anel ligado ao átomo carregado passam a ser nomeados (`1-fenil-1-metilpiperidin-1-io`): o substituinte em anel fazia o átomo parecer um átomo de fusão.
- Bancada (com a seção de cátions acima): 14 820 estruturas nomeadas (+21, todas exemplos do Blue Book de P-73, P-74 e P-103; nenhuma perdida ou mudada).
- Continuam recusados: o cátion de anel como prefixo (`(1-metilpiridin-1-io-2-il)metaneto`), prefixos catiônicos num parente catiônico (P-73.7), dois ânions unidos pelo cátion, íons em sistemas fundidos.
## 0.10.13

### Nomenclatura (conjuntos de anéis hidrogenados, P-31.2.3.3.5)

- Componentes do mesmo esqueleto ligados por ligação simples, mas hidrogenados de modos diferentes, formam um conjunto de anéis com prefixos hidro. O nome parte do conjunto mancude (benzeno, heteromonociclo mancude ou fundido). Antes essas estruturas eram recusadas.
  - Numeração: primeiro as junções, depois o hidrogênio indicado, os sufixos, o hidrogênio adicionado e os prefixos hidro. A divisão em hidrogênio indicado, adicionado e hidro segue a mesma regra dos fundidos e heteromonociclos.
  - Exemplos do Blue Book que agora saem com o PIN: `1,2′,3′,4-tetra-hidro-2,2′-binaftaleno`, `1,2-di-hidro-2,2′-binaftaleno`, `1′,2′,3′,4′-tetra-hidro-1,2′-binaftaleno`, `1²,1⁵,2²,2³-tetra-hidro-1¹,2¹:2⁴,3¹-terfenila`, o tetracosa-hidrossexifenila, `1¹,1⁶,2³,2⁴,3²,3⁵-hexa-hidro-1²,2⁵:2²,3⁴-terpiridina`, `1⁷,1⁸,2⁷,2⁸,3⁷,3⁸-hexa-hidro-1²,2⁷:2²,3⁷-terquinolina`, `3a,3′a,4,4′,5,5′,6,6′,7,7′,7a,7′a-dodeca-hidro-1H,1′H-2,2′-bi-indol`, `1,2,3,4,5,6-hexa-hidro-2,2′-bipiridina`.
  - Com sufixo e como substituinte, os prefixos hidro vêm antes do colchete: `2,3-di-hidro[1,1′-bifenil]-4-ol`, `[1,1′-bifenil]-4(1H)-ona`, `ácido (2,3-di-hidro[1,1′-bifenil]-4-il)acético`, `3,4,5,6-tetra-hidro-2H-[1,4′-bipiridin]-4-ol`.
  - Benzeno com um único ciclo-hexano continua `ciclo-hexilbenzeno` (P-54.3).
  - Continuam recusados os conjuntos de monociclos de carbono sem nenhum anel benzênico, cujo PIN é o conjunto saturado com terminações "eno", e os fundidos sem nenhuma ligação dupla de anel.
- Leitura: os mesmos nomes, inclusive com hidrogênio adicionado e sufixos de ligação dupla (`-ona`) em conjuntos.
- Bancada: 13 392 estruturas nomeadas (+20, nenhuma perdida ou mudada).

### Nomenclatura (íons e sais, P-72, P-73, P-77: etapa E1)

- Ânions de grupos característicos, como sufixo do grupo principal (P-72.2.2.2): `-oato` e `-carboxilato` (`propanoato`, `ciclo-hexanocarboxilato`, `piridina-2,6-dicarboxilato`), mantidos `acetato`, `formato`, `oxalato` e `benzoato`; `-olato` (`propan-2-olato`, `benzeno-1,2-bis(olato)`, mantido `fenolato`), `-tiolato`, `-peroxolato`, `-sulfonato`, `-sulfinato`, `-peroxoato`; `-amineto` e `-imineto` (P-72.2.2.2.3: `etano-1,2-bis(amineto)`).
- Cátions (P-73): `-amínio` e `-imínio` (`N,N,N-trimetiletanamínio`, `N-metiletanimínio`, mantido `anilínio`); `-io` num átomo do esqueleto (P-73.1.1.2: `1-metilpiridin-1-io`, `3-metil-1,3-tiazol-3-io`, `1,4-dioxano-1,4-di-io`, `1-metil-1-azabiciclo[2.2.1]heptan-1-io`).
- Carbocátions `-ílio` (P-73.2.2.1): `propan-2-ílio`, `propano-1,3-bis(ílio)`, `furan-2-ílio`, `espiro[4.5]decan-8-ílio`. Cadeia ou monociclo saturado com a carga na posição 1 usa a forma contraída do grupo substituinte (P-29.2): `metílio`, `propílio`, `ciclobutílio`.
- Carbânions `-eto` (P-72.2.2.1): `metaneto`, `2-metilpropan-2-eto`, `ciclopenta-2,4-dien-1-eto`, `1,4-di-hidronaftaleno-1,4-dieto`, `etineto`.
- Senioridade (P-41): ânion antes de cátion, cátion antes de qualquer classe neutra; entre íons, decide a classe do grupo neutro. Um grupo ácido neutro ao lado do ânion de outro vira prefixo `carboxi` (P-65.6.2.3.1, método 1: `3-carboxipropanoato`). A mesma regra vale para ácidos neutros que não cabem no parente: `ácido 2-(4-bromo-2-carboxifenoxi)-5-fluorobenzoico`, que antes era recusado.
- Sais (P-72.2.2.3, P-77.3): "ânion de cátion", com contraíons monoatômicos (lítio, sódio, potássio, rubídio, césio, magnésio, cálcio, estrôncio, bário; fluoreto, cloreto, brometo, iodeto) ou com dois íons orgânicos. Os multiplicadores seguem as cargas: `acetato de sódio`, `benzeno-1,2-bis(olato) de dissódio`, `diacetato de cálcio`, `bis(cloroacetato) de cálcio` (`dicloroacetato` seria outro ânion), `dicloreto de etano-1,2-bis(amínio)`, `acetato de etanamínio`, `3-carboxipropanoato de potássio`. Uma estrutura fora da proporção mínima (dois acetatos de sódio) não recebe nome.
- Grafia portuguesa seguindo a adaptação brasileira do Livro Vermelho (Toma et al., USP 2014): cátion "-io", acentuado quando se liga direto ao radical (`amínio`, `anilínio`, `-ílio`), e ânion "-eto" (`metaneto`, como cloreto e acetileto). Formato, como nos ésteres (`formato de metila`).
- Leitura: todos esses nomes, também em inglês (`sodium acetate`, `N,N,N-trimethylmethanaminium iodide`, `propylium`, `cyclopenta-2,4-dien-1-ide`). Ésteres em inglês (`ethyl acetate`, `ethyl methyl propanedioate`) agora são lidos como ésteres. Antes as palavras eram juntadas e, com os ânions, "ethylacetate" seria lido como um acetato substituído.
- Corrigido: nos grupos centrais compostos de nomes multiplicativos faltava o hífen antes do locante (`carboniloxi2,1-fenilenooxi` → `carboniloxi-2,1-fenilenooxi`).
- Corrigido: o haleto de acila deixa de ser nomeado por classe funcional quando a molécula tem uma classe mais sênior (P-41: ácidos, anidridos, ésteres). `ClC(=O)CCC(=O)OC` era `cloreto de 4-metoxi-4-oxobutanoíla` e passa a `4-cloro-4-oxobutanoato de metila`, o PIN do Blue Book.
- Corrigido: a leitura de um éster multiplicativo (`3,3′-oxidibenzoato de dimetila`) descartava os grupos organila e devolvia o ácido. Agora o nome é recusado; ésteres multiplicativos ficam pendentes. Em inglês, organilas entre colchetes são lidas (`bis[2-(acetyloxy)ethyl] propanedioate`).
- Recusados: íons em sistemas orto-fundidos insaturados (`quinolizin-5-io`, um benzoditiocínio), cujo PIN é um nome de fusão. A percepção de fundidos ainda não aceita átomo carregado, e o nome de von Baeyer que sairia no lugar não é o PIN.
- Química: S⁻ e Se⁻ com uma ligação (tiolatos) passam a ser estados formais válidos. A validação da estrutura lida de um nome aceita carbânions e carbocátions com três ligações.
- Biblioteca: saíram os sinônimos em inglês de ésteres que o leitor agora lê sozinho (`ethyl acetate`, `methyl benzoate`…).
- Bancada: 14 682 estruturas nomeadas (+1 290). A família íons passou de 0 a 44%, os carboxilatos de 0 a 80%, os alcóxidos de 0 a 75% e os sais de amônio de 0 a 71%. No Blue Book, P-7 passou de 0,7% a 23%. 1 352 estruturas ganharam nome. 6 foram perdidas: cloretos de acila com ácido fosfônico, que é mais sênior (P-41); os nomes antigos não eram o PIN e esses casos agora são recusados. 10 mudaram, todos para o grupo mais sênior (éster, peroxiácido, ácido sulfônico ou sulfínico no lugar do haleto de acila).

### Nomenclatura (cátions mononucleares e N-óxidos, P-73.1.1.1, P-62.5: etapa E2)

- Cátions mononucleares substituídos (P-73.1.1.1): `azânio`, `fosfânio`, `arsânio`, `estibânio`, `oxidânio`, `sulfânio`, `selânio` e `telânio` com prefixos sem locantes (`trimetilsulfânio`, `tetrametilfosfânio`, `brometo de trifenil(fenilmetil)fosfânio`, `etilidenooxidânio`, `benzoildi(metil)sulfânio`). Sem locantes, os prefixos depois do primeiro vêm entre parênteses, como no Blue Book (P-16.5.1.3.1: `di(metil)`, `tri(fenil)`). O nitrogênio ligado a carbono continua sendo amínio (P-73.1.2).
- N-óxidos de aminas (P-62.5): nome de classe funcional `<amina> N-óxido`, o PIN do Blue Book (`N,N-dimetilmetanamina N-óxido`, `5-(dimetilamino)-N,N-dimetilpentan-1-amina N-óxido`, `2-(3-carbamoil-5-carboxifenil)etan-1-amina N-óxido`). O N-óxido fica com os zwitterions na ordem de P-41: vem acima dos cátions e de todas as classes neutras, e as outras aminas viram prefixos amino. Também é lido em inglês (`N,N-dimethylmethanamine N-oxide`).
- Prefixo `carboxi` dentro de um substituinte (P-65.1.2.3): `ácido 4-(carboximetil)benzoico`, `ácido 4-[4-(2-carboxietil)fenil]butanoico`, `brometo de (2-carboxietil)di(metil)sulfânio`. Antes eram recusados.
- Corrigido: o prefixo cicloalcanocarbonila passa a vir entre parênteses, como no Blue Book: `ácido 2-ciclo-hexanocarbonilbenzoico` → `ácido 2-(ciclo-hexanocarbonil)benzoico`.
- Corrigido: guanidínio, urônio e amidínio saíam como imínio (`N,N-dimetilguanidinium` era `1-amino-1-(dimetilamino)metanimínio`). Agora são recusados até ganharem os nomes próprios (P-73.1.2.2).
- Corrigido: o acílio de enxofre ou fósforo (`etenossulfinílio`, `dimetilfosfinoílio`, P-73.2.3) saía como sulfânio com oxo. Agora é recusado.
- Leitura: um nome multiplicativo que não tem grupo central válido deixa os outros leitores tentarem (`(2-hidroxietil)di(metil)sulfânio`).
- Bancada: 14 799 estruturas nomeadas (+117). A família íons passou de 44% a 68%; no Blue Book, P-7 passou de 23% a 26%. 119 estruturas ganharam nome. 2 foram perdidas: o guanidínio e o urônio, cujos nomes antigos estavam errados. 2 mudaram: o ciclo-hexanocarbonil passou a vir entre parênteses.

## 0.10.12

### Nomenclatura (conjuntos de anéis, P-28: etapa D3)

O modelo de conjunto de anéis foi refeito num módulo próprio (`ring-assemblies.js`). Antes ele só conhecia dois monociclos idênticos.

- Conjuntos de dois a seis componentes idênticos, cada um ligado ao seguinte por ligação simples: benzeno, cicloalcanos, heteromonociclos, fundidos e sistemas de von Baeyer e espiro.
  - Dois componentes levam locantes com linha: `1,2′-binaftaleno`, `2,2′-bi(biciclo[2.2.2]octano)`. Três ou mais levam locantes compostos (P-28.3.1): `1¹,2¹:2⁴,3¹-terfenila`, `1¹,2¹:2²,3¹-terciclopropano`, `1²,2²:2⁶,3²:3⁶,4²-quaterpiridina`.
  - Cada componente mantém a sua numeração. As junções recebem os menores locantes, primeiro como conjunto e depois na ordem de citação.
  - O nome do componente vai entre parênteses depois de "bi" quando é cicloalcano, sistema de von Baeyer ou espiro, ou começa por locante: `1,1′-bi(ciclopropano)`, mas `terciclopropano`.
- Hidrogênio indicado do conjunto inteiro, na frente do nome (P-28.2.3). Ele é calculado a partir das junções: um átomo de junção que não pode ter ligação dupla fica sem hidrogênio indicado. Exemplos: `6H,6′H-2,2′-bipirano` (antes `2H,2′H-6,6′-bipirano`), `1,1′-bipirrol` (antes `1H,1′H-1,1′-bipirrol`), `3a,3′a-bi-indeno`, `2H-1,2′-bipiridina`, `1¹H,3³H-1³,2³:2³,3³-terindol`.
- Sufixos em qualquer conjunto, com o nome entre colchetes e o hidrogênio indicado fora deles: `[2,2′-binaftaleno]-1,1′-diol`, `[1,1′-bi(ciclo-hexan)]-4-ol`, `ácido [1,2′-binaftaleno]-2-sulfônico`, `[1¹,2¹:2⁴,3¹-terfenil]-1²,1⁶,2³,2⁵-tetrol`.
- Conjuntos ramificados (P-28.6): o conjunto não ramificado mais longo, com os menores locantes de junção, e o resto como substituinte: `2⁵-fenil-1¹,2¹:2³,3¹-terfenila`, `2³-fenil-1¹,2¹:2²,3¹-terfenila`.
- Prefixos "a" (P-28.4): os sistemas de von Baeyer e espiro e os monociclos de mais de dez membros entram pelo esqueleto de hidrocarboneto. Os heteroátomos são citados na frente do nome e não precisam ser iguais em cada componente: `3,3′-dioxa-1,1′-bi(ciclotetradecano)`, `3′-oxa-2-tia-1,1′-bi(ciclotetradecano)`, `5,6′-diaza-2,2′-bi(biciclo[2.2.2]octano)`, `1³,2³,3⁴-trioxa-1¹,2¹:2⁶,3¹-tercicloundecano`.
- Na escolha do parente, um conjunto de anéis vem depois de um sistema de outro tipo com os mesmos critérios gerais (P-44.2.2.2).
- Saíam nomes substitutivos no lugar do conjunto, que agora sai com o nome certo: `1-(naftalen-2-il)naftaleno` → `1,2′-binaftaleno`; `1-(2H-indol-2-il)-1H-indol` → `2′H-1,2′-bi-indol`; `3-(1H-indol-3-il)-3-(3H-indol-3-il)-3H-indol` → `1¹H,3³H-1³,2³:2³,3³-terindol`.
- Grupos substituintes de qualquer conjunto (P-29.3), numerados como o conjunto, depois pela valência livre e pelos prefixos: `([2,2′-bipiridin]-5-il)metanol`, `([1¹,2¹:2⁴,3¹-terfenil]-1⁴-il)metanol`, `([1,1′-bi(ciclo-hexan)]-4-il)metanol`, `([2,2′-bifuran]-5-il)metanol`. Antes só havia `[1,1′-bifenil]-n-il`. A leitura aceita os mesmos nomes e ainda `bifenil-4-il`, de uso geral.
- Recusados (antes saíam nomes substitutivos, que não são o PIN): conjuntos de componentes de mesmo esqueleto que diferem só na hidrogenação. O PIN deles leva prefixos hidro (P-31.2.3.3.5: `1,2′,3′,4-tetra-hidro-2,2′-binaftaleno`, `1,2,3,4,5,6-hexa-hidro-2,2′-bipiridina`, o tetracosa-hidrossexifenila). A exceção é benzeno com ciclo-hexano sozinhos, que continua `ciclo-hexilbenzeno` (P-54.3). Também são recusados conjuntos com prefixos "a" de elementos ainda não suportados.
- Recusadas as estruturas lineares cujo PIN é um nome de fano (P-52.2.5.3): pelo menos sete nós, sendo quatro ou mais anéis ou sistemas de anéis, dois deles nas pontas. Exemplos: `2,4,6-trioxa-1,7(1),3,5(1,4)-tetrabenzenaheptaphane` (nome do Blue Book em inglês), que antes saía como nome substitutivo, e o heptafano de P-44.2.2.2.7. Fanos são da etapa G.
- Ordem alfanumérica: os locantes compostos e os dois-pontos dos nomes de conjunto não entram na comparação (`anidrido acético [1¹,2¹:2⁴,3¹-terfenil]-1⁴-carboxílico`).
- Leitura: os mesmos nomes, com locantes compostos nos prefixos (`2⁵-cloro-1¹,2¹:2³,3¹-terfenila`) e nos prefixos "a". Um hidrogênio indicado que a junção torna desnecessário é recusado (`1H,1′H-1,1′-bipirrol`).

### Nomenclatura (nomes errados corrigidos)

A estratégia mudou: as etapas seguintes podem começar com pendências recusadas (`null`) das anteriores, mas um nome errado é corrigido logo ou passa a ser recusado. Esta versão corrige os nomes errados conhecidos.

- Omissão de locantes (P-14.3.4), num módulo próprio (`locant-omission.js`) usado pelo gerador e pelo leitor:
  - A ligação múltipla de uma cadeia de dois átomos nunca tem locante, mesmo substituída ou com sufixo (P-14.3.4.2 (d)): `cloroeteno`, `etenol`, `2-cloroeten-1-ol`, `(1Z)-1,2-dibromo-1-cloro-2-iodoeteno`, que antes saíam `cloroet-1-eno`, `et-1-enol`…
  - Quando todos os hidrogênios substituíveis do parente são trocados pelo mesmo prefixo, os locantes dos prefixos caem (P-14.3.4.5): `hexacloroetano`, `ácido heptafluorobutanoico`, `heptafluorobutanal`, `hexaclorobenzeno`, `pentacloropiridina`, `octafluoronaftaleno`, `decafluorobiciclo[2.1.1]hexano`. Isso vale também para os grupos substituintes: `1-cloro-2-(pentafluoroetil)benzeno`, `(tricloroetenil)benzeno`. Os hidrogênios de calcogênios e de formila não contam. O N de um sufixo (amida, amina) tem hidrogênios substituíveis, então `2,2,3,3,3-pentafluoropropanamida` mantém os locantes.
  - Quando todos os hidrogênios substituíveis do parente estão no mesmo locante (P-14.3.4.6): `clorotrioxetano`, `cloro(fluoro)trioxetano`, `ácido cloropropanodioico`, `ácido hidroxibut-2-inoico`. O texto limita essa regra aos compostos parentais: num grupo substituinte o locante fica (`(3-cloroprop-1-in-1-il)benzeno`).
  - Um etenil substituído cita o locante da valência livre (P-14.3.4.4): `(2-cloroeten-1-il)benzeno`, antes `(2-cloroetenil)benzeno`.
- Anidridos mistos: os ácidos em ordem alfanumérica (P-14.5), primeiro pelas letras e depois pelos locantes. Sai `anidrido acético 4-clorobenzoico`, antes `anidrido 4-clorobenzoico acético`.
- Monociclos de mais de dez membros com um só heteroátomo citam o locante 1 quando o nome tem outros locantes (P-22.2.3.2.1): `1-oxacicloundeca-2,4,6,8,10-pentaeno`, mas `tiaciclododecano`.
- Recusados até a etapa que os nomeia:
  - o ácido fosfônico como grupo principal (P-67.1.1). Ele é um parente funcional (`ácido fenilfosfônico`, `etano-1,2-diilbis(ácido fosfônico)`), e não sufixo: antes saía `ácido benzenofosfônico`. Como prefixo continua nomeado (`ácido 3-fosfonopropanoico`).
  - os cetenos (P-64), antes tomados por aldeídos (`et-1-enal`, `prop-1-enal`).
- Leitura: um prefixo único sem locante não é mais posto num heteroátomo de anel. Antes, `clorotrioxetano` dava um erro de valência, em vez de ser lido.
- Leitura de anidridos: os estereodescritores do segundo ácido acompanham os seus átomos (`anidrido acético (2S)-2-metilbutanoico`).

## 0.10.11

### Nomenclatura (fundidos com ponte, P-25.4)

- Pontes polivalentes compostas (P-25.4.2.3): uma cadeia de pontes simples de elementos diferentes, cada uma com as valências que a ligam ao fundido e às vizinhas: `9H-9,10-(metanooximeteno)antraceno`, `10H-9,10-(azenoeteno)antraceno`, `(epoxietano[1,2,2]tri-il)`. Só a primeira ponte simples leva "epi". Cada uma depois da primeira é numerada a partir da ponta ligada à anterior (P-25.4.2.3.2).
- Uma ponte ligada por duas ligações simples, com uma dupla entre duas pontes simples, é nomeada pelas pontes polivalentes que a formam: `9,10-(azenometeno)antraceno`. Ela não conta como ponte polivalente na escolha das pontes.
- Ponte polivalente de anel (P-25.4.2.2.2): `(epibenzeno[1,2,3,4]tetrail)`, lida e gerada; o anel é numerado com os menores locantes para as valências livres. Só o benzeno, o único anel que o Blue Book mostra nessa forma.
- As pontes passam a ser lidas em todas as formas de Kekulé com o mínimo de duplas entre ponte e fundido, e não só numa. A escolha entre elas segue P-25.4.3.4.2 (h): mais pontes bivalentes e, depois, as menores valências das pontes simples ("diil" antes de "ililideno", "tri-il", "di-ilideno"…). Assim sai `(azenoeteno)`, e não `(azenoetanodi-ilideno)`.
- Uma parte que forma uma ponte polivalente inteira também é examinada como ponte independente com pontes dependentes, que tem menos pontes polivalentes (P-25.4.3.4.2 (e)).

### Testes

- A bancada do retrato completo foi refeita, com 20 000 estruturas.
  - Ela inclui os exemplos do Blue Book: o nome sob cada figura das recomendações de 2013, convertido em estrutura pelo OPSIN (`scripts/bluebook-examples.mjs`, `tests/fixtures/nomenclature-bluebook.tsv`). As contagens saem por capítulo e por subcapítulo.
  - Ganhou famílias novas: espiro com componente policíclico, estereoisômeros, outros heteroátomos, íons, e mais esqueletos de anéis, fundidos, conjuntos e fundidos com ponte.
  - As contagens anteriores deixam de ser comparáveis.

### Nomenclatura (espiro com componente policíclico, P-24.3, P-24.5)

- Sistemas monoespiro com um componente policíclico (fundido ou von Baeyer) passam a ter nome, formado pelos nomes dos componentes: diferentes em ordem alfanumérica, com os locantes do segundo com linha (`espiro[ciclo-hexano-1,1′-indeno]`, `espiro[piperidina-4,9′-xanteno]`, `1′H-espiro[imidazolidina-4,2′-quinoxalina]`, `espiro[[1,2]benzoditiol-3,2′-[1,3]benzoditiol]`, `espiro[biciclo[2.2.2]octano-2,3′-biciclo[3.2.1]octano]`), idênticos com "espirobi" (`1,1′-espirobi[indeno]`, `1H,1′H-2,2′-espirobi[naftaleno]`, `2,4′-espirobi[[1]benzopirano]`). São todos exemplos do Blue Book.
- O átomo espiro recebe os menores locantes, primeiro como conjunto, depois na ordem de citação; entre componentes idênticos, o locante menor fica sem linha (P-24.3.3).
- O conjunto é tornado mancude depois de montado (P-24.3.2): o hidrogênio indicado vem antes do nome inteiro, e os componentes mancude levam prefixos hidro (`2′,3′-di-hidroespiro[ciclo-hexano-1,1′-indeno]`). Um componente de nome saturado (ciclo-hexano, piperidina, biciclo[…]) fica com ligações simples; com duplas, o nome ainda é recusado.
- Com sufixo, a vogal final se elide dentro do colchete: `espiro[ciclo-hexano-1,1′-inden]-4-ol`, `espiro[ciclo-hexano-1,1′-inden]-3′(2′H)-ona`. Prefixos e estereodescritores usam locantes com linha: `(3′S)-3′-metil-2′,3′-di-hidroespiro[ciclopentano-1,1′-indeno]`.
- Como substituinte: `ácido (espiro[ciclo-hexano-1,1′-inden]-3′-il)acético`. Os colchetes do nome espiro, que fazem parte do nome do parente, não contam na ordem de aninhamento dos sinais (P-16.5.4).
- Componentes von Baeyer com heteroátomos, e monociclos com mais de dez membros, entram com o nome do hidrocarboneto. Os heteroátomos vão como prefixos "a" na frente do nome inteiro, com os locantes do sistema. Na numeração, decidem primeiro os átomos espiro, depois os heteroátomos (P-24.3.4, P-24.5.2, P-24.5.4).
  - `6,6′-dioxa-3,3′-espirobi[biciclo[3.2.1]octano]`
  - `3-tiaespiro[biciclo[2.2.2]octano-2,9′-fluoreno]`
- Três ou mais componentes em cadeia: idênticos com `dispiroter` (P-24.4: `1H,1′H,1′′H,3′H-2,2′:7′,2′′-dispiroter[naftaleno]`), diferentes citados em sequência a partir do terminal que vem antes em ordem alfanumérica (P-24.6).
  - `dispiro[fluoreno-9,1′-ciclo-hexano-4′,1′′-indeno]`
  - `7′-azadispiro[fluoreno-9,2′-biciclo[2.2.1]heptano-5′,1′′-indeno]`
- Locantes com até quatro linhas, ordenados como manda P-14.3.5: `4 < 4′ < 4′′ < 4a < 4′a`. Com letra, a linha vem depois do número: `4′a`, que antes saía `4a′`.
- A ordem alfanumérica dos componentes passa a comparar os locantes como conjunto: `[3,1]benzoxazina` vem antes de `[2,3]benzoxazina`. Os descritores de von Baeyer seguem comparados na ordem citada.
- Um O, S ou N de anel com número de ligações fora do padrão (enxofre com quatro ligações, sulfóxidos e sulfonas cíclicos) exige a convenção λ, que ainda não existe. Esses compostos ficam sem nome, em vez de sair um nome sem o λ, como `1-oxotiofeno`.
- A fixture do Blue Book também reconhece os cabeçalhos de seção com âncora. Seis exemplos entraram na bancada no lugar de seis estruturas sorteadas.

## 0.10.10

### Visualizador 3D

- A legenda do 3D não mostra mais a contagem de átomos e ligações nem o tempo do cálculo: fica só se a geometria foi relaxada e a simetria.
- Anáglifo mais leve: os dois olhos são juntados direto nos pixels do rasterizador, sem ler a imagem de volta dos canvases; no Chromium, o giro passou de cerca de 42 para 59 quadros por segundo (o limite da tela). Rótulos, ângulos e dipolos de cada olho são desenhados depois, direto no canvas final, só nos canais do seu olho (com rótulos e dipolos ligados, de 38 para 45 quadros por segundo).
- A legenda do 3D mostra a simetria da molécula pelo seu grupo pontual (notação de Schoenflies: C1, Cs, C2v, D6h, Td, D∞h…, com o índice subscrito). O grupo é o da geometria mostrada, com tolerância de 0,3 Å para os desvios da geometria aproximada; uma conformação diferente da ideal (ou um 3D relaxado em outra forma) dá outro grupo.
- Opção **Planos de simetria**, nas opções de exibição: mostra os planos de simetria da molécula como retângulos translúcidos que a cobrem, com profundidade: a parte de um átomo à frente do plano fica por cima dele, e a de trás, por baixo. Fica desativada quando a molécula não tem planos ou tem infinitos (moléculas lineares). Os planos são escolhidos pelo menor desvio, na quantidade que o grupo tem (C2v 2, D6h 7, Oh 9…).

### Nomenclatura (fundidos com ponte, P-25.4)

- Pontes que são sistemas fundidos com nome próprio, com o nome do hidreto (P-25.4.2.1.3): `6b,12b-[1,8]naftalenoacenaftileno[1,2-a]acenaftileno`, exemplo do Blue Book. Os átomos de fusão da ponte são numerados com letra, como num fundido (P-25.4.4: `13a`, `17a`); quando o nome da ponte é o de um prefixo de fusão, leva "epi" (`[1,3]epindeno`).
- Pontes compostas com anel (P-25.4.2.3): `6,13-(metano[1,2]benzenometano)pentaceno` (exemplo do Blue Book), `9,10-di-hidro-9,10-(epoxi[1,4]benzeno)antraceno`, `9,10-di-hidro-9,10-([3,2]furanometano)antraceno`. A ponte simples citada primeiro é escolhida pelos critérios de P-25.4.2.3.1: heteroátomo, sistema de anéis mais antigo, cadeia mais longa, ordem alfanumérica. Os locantes do anel seguem a ordem da ponte, e cada parte é numerada inteira antes da seguinte (P-25.4.4).
- Uma ponte é agora tratada como uma sequência de cadeias e anéis. Uma estrutura com ponte de anel fundido que pertence a um sistema maior fica com o sistema maior, como manda P-25.4.3.4.2 (a): o tripticeno com um naftaleno sai `7,12-di-hidro-7,12-[1,2]benzenotetrafeno`.
- Pontes polivalentes (P-25.4.2.2), entre parênteses: de um átomo (`1H-1,4-(meteno)naftaleno`, `1H-1,4-(azeno)naftaleno`, `(epinitrilo)`, `(epimetanotri-il)`, `(epimetanodi-ililideno)`) e de cadeia (`9H-9,10-(epietanililideno)antraceno`, `(epipropano[1,1,2,3]tetrail)`). Os locantes das valências ficam entre colchetes antes da terminação, e são omitidos quando não há outro arranjo. No nome, os locantes do fundido vêm na ordem das valências: primeiro os de "il", depois os de "ilideno".
- O átomo de ponte ligado por dupla ao fundido entra no sistema de duplas do conjunto. Assim, o nome não depende da forma de Kekulé desenhada. Quando a dupla pode ficar de qualquer lado, o "il" vai para o locante menor (P-25.4.2.2.1).
- Pontes dependentes (P-25.4.1.9), ligadas a átomos de uma ponte independente: são citadas antes de todas as independentes e numeradas depois delas (P-25.4.3.1, P-25.4.5.1). Exemplo: `13,16-epoxi-9,10-[1,2]benzeno-1,4:5,8-diepoxiantraceno`.
- A escolha do fundido e das pontes passou a aplicar os critérios (e) a (i) de P-25.4.3.4.2: menos pontes polivalentes, menos pontes dependentes e menos átomos nelas, mais pontes bivalentes, e os menores locantes, primeiro das pontes independentes e depois das dependentes.
- Uma ponte de anel conjugada com o fundido não vira mais "polivalente" por causa da forma de Kekulé: as pontes são lidas numa forma sem dupla entre ponte e fundido, quando ela existe.
- A busca pelo fundido descarta conjuntos que já não podem ter tantos anéis e átomos quanto o melhor achado. O limite subiu de 20 000 para 50 000 conjuntos examinados.
- Correções nos nomes de fusão:
  - o locante de um átomo interno vizinho de um heteroátomo de fusão (`8¹`, P-25.3.3.1.3) não era lido, e a estrutura fazia o app dar erro;
  - um nome multiparental era formado com componentes base fundidos entre si (`antra[1,9-bc:8,9-b′c′]diazeto`, nome errado). Agora os componentes base de um nome multiparental não compartilham átomos (P-25.3.7.1).

### Geometria 3D

- Centros sem par isolado e com três ligantes ficam trigonais planos (BF₃, carbocátions); antes, piramidais.
- Centros com cinco ou seis ligantes (PCl₅, SF₆) formam bipirâmide trigonal e octaedro regular, em vez de tentar ângulos tetraédricos entre todos os pares.
- Anéis saturados de seis átomos sem centros quirais partem e ficam em cadeira (ciclo-hexano D3d, decalina, adamantano Td); antes, o ciclo-hexano podia sair em barco torcido. Anéis forçados a barco (biciclo[2.2.2]octano) ficam de fora.
- Ligações simples entre um centro sp³ e um O, N ou S também giram para a conformação alternada, com o H de um OH anti ao ramo pesado (etanol Cs); ligações entre um centro sp³ e um sp² deixam um substituinte eclipsando a ligação múltipla (metilas do tolueno e do ácido acético).
- O oxigênio de um OH ligado a um sistema π fica sp² e plano, com o H na forma syn quando o desenho não decide o lado (ácidos carboxílicos, fenol).
- Com isso, a simetria da legenda sai certa em 44 moléculas de referência, no 3D rápido e no relaxado. No retrato da geometria 3D, uma molécula a menos tem ligação fora do comprimento; as demais contagens não mudam.

### Editor

- As ferramentas de ligação e de cadeia mudam o ângulo em degraus de 15°, contados na tela (também com a vista girada). Antes, a ligação ia de 30° em 30° e a cadeia não tinha degraus.
- Com Shift apertado, o ângulo fica livre.
- Enquanto a cadeia é arrastada, um número ao lado do cursor mostra quantos carbonos ela vai acrescentar.

### Biblioteca interna

- A biblioteca guarda só o que a nomenclatura ainda não faz sozinha. Saíram as 64 estruturas que o app já nomeia: o nome mostrado passa a ser sempre o do gerador, e não um nome guardado (vários estavam desatualizados: `propan-2-ilbenzeno`, `1,4-di-hidroxibenzeno`, `metanoato de etila`). Saíram também os nomes que o leitor já entende (`naftaleno`, `piridina`, `benzeno`, `fenol`, `acetamida`, `ácido acético`…).
- Os nomes alternativos (triviais, comerciais e em inglês: `cafeína`, `tolueno`, `aspirina`, aminoácidos, açúcares, `1-buteno`…) continuam reconhecidos e apontam para o nome que o app dá à estrutura. Ficam com estrutura própria só as 24 substâncias que o app ainda não nomeia (inorgânicos, íons, sais, arginina e ureia). A tabela `IUPAC_NAMES` deixou de existir: o nome IUPAC dessas substâncias fica na própria entrada.

### Testes

- `tests/library.test.mjs` acusa uma estrutura da biblioteca que o app passou a nomear e um sinônimo que o leitor passou a entender. As estruturas retiradas da biblioteca continuam no retrato da nomenclatura (`nomenclature-extra-structures.txt`).

## 0.10.9

### Nomenclatura (fundidos com ponte, P-25.4)

- Sistemas fundidos com ponte, preferidos aos nomes de von Baeyer (P-52.2.5.2), também saturados: `9,10-di-hidro-9,10-etanoantraceno`, `1,4-di-hidro-1,4-epoxinaftaleno`, `1,4-di-hidro-1,4-metanonaftaleno`, `octa-hidro-4a,8a-etanonaftaleno`, `9H-9,10-etanoacridina`. Pontes acíclicas bivalentes simples (`metano`, `etano`, `eteno`, `prop[1]eno`, `buta[1,3]dieno`, `epoxi`, `epidioxi`, `sulfano`, `azano`, `diazeno`…) e compostas (`1,4:8,5-bis(epoximetano)antraceno`, `5,1-(epoximetanossulfano)octaleno`), com os locantes na ordem que o nome indica.
- Escolha do sistema fundido e das pontes pelos critérios de P-25.4.3.4.2, P-25.4.3.3 e P-44.2.2.2.4: `5,8-epoxi-1,3-metanoantraceno`, `1,4-di-hidro-1,4-etanoantraceno` (não `tetra-hidro-1,4-etenoantraceno`), `2H-3,5-(epoximetano)furo[3,4-b]pirano`.
- Átomos de ponte numerados depois do sistema fundido, a partir da ponte e da ponta ligadas à cabeça de ponte de maior locante (P-25.4.4, P-25.4.5): `ácido 9,10-di-hidro-9,10-etanoantraceno-11-carboxílico`, `1,4-etano-5,8-metanoantraceno`. Como parente, com sufixos, prefixos e estereodescritores, e como substituinte (`9,10-di-hidro-9,10-etanoantracen-2-il`).
- Pontes de monociclo (P-25.4.2.1.2, P-25.4.2.1.3, P-25.4.2.1.5): `[1,2]benzeno`, `[1,2]epiciclopenta`, `[2,3]furano`, `[2,5]epipirano`, `[3,4]epipirrolo`, com os locantes próprios entre colchetes e "epi" quando o nome coincide com o prefixo de fusão. O tripticeno sai `9,10-di-hidro-9,10-[1,2]benzenoantraceno` (antes, nome de von Baeyer), também como substituinte (`2-[9,10-[1,2]benzenoantracen-9(10H)-il]etan-1-ol`); `10,5-[2,3]furanobenzo[g]quinolina`, `12H-5,10-[2,5]epipiranobenzo[g]quinolina`, `5,12:6,11-di[1,2]benzenodibenzo[a,e][8]anuleno`. Átomos do anel de ponte numerados a partir do ligado à cabeça de ponte de maior locante, com os menores locantes para os heteroátomos e depois para o outro átomo ligado (P-25.4.4.1); o anel de ponte recebe suas ligações duplas à parte do fundido (P-25.7.1.1).
- A decomposição em fundido e pontes considera também pontes de anel, e recusa o nome quando uma alternativa não nomeável aqui (ponte polivalente ou dependente, fundido sem nome implementado) poderia ser preferida.
- Senioridade de sistemas fundidos (P-44.2.2.2.3): letras e números menores no descritor de fusão.

### Testes

- Retrato completo da nomenclatura refeito: em vez de ~23 000 combinações de cadeias (metade delas a mesma molécula escrita de outro jeito, e nenhum heterociclo, fundido, sal ou estereodescritor), uma bancada fixa de 17 500 estruturas distintas (`tests/support/nomenclature-corpus.mjs`): 47 grupos (as 21 classes de P-41, sais, íons e grupos só de prefixo) em 59 esqueletos de um lugar (cadeias com E/Z e R/S, monociclos, heteromonociclos, fundidos, von Baeyer, espiro, conjuntos de anéis, fundidos com ponte), pares e trios de grupos, unidades idênticas e cadeias unidas. Cerca de 20 000 estruturas no total, em menos de 5 minutos (antes ~10). O script mostra as estruturas nomeadas da bancada, no total, por família e por grupo, com a variação em relação ao retrato gravado, e classifica as diferenças em ganhou nome, perdeu nome e mudou. Na bancada, a 0.10.8 e a 0.10.9 nomeiam 13 110 (74,9%); 40 nomes mudaram de von Baeyer para fundido com ponte.

## 0.10.8

### Nomenclatura (pendências dos fundidos)

- Nomes de fusão peri (P-25.3.1.3, P-25.3.8.4), todos os lados da base citados juntos e os carbonos de fusão do componente anexado omitidos: `nafto[2,1,8-def]quinolina`, `6H-pirrolo[3,2,1-de]acridina`, `dibenzo[cd,lm]perileno`; o benzo[a]pireno sai `benzo[pqr]tetrafeno`. Heteroátomos internos numerados depois da periferia (P-25.3.3.2). Anéis de três e quatro membros como componentes (`nafto[1,8a-b]azirina`).
- Nomes retidos peri-fundidos da Tabela 2.7 (`acenaftileno`, `fluoranteno`, `aceantrileno`, `acefenantrileno`, `pleiadeno`, `rubiceno`, `ovaleno`, `pirantreno`, `s-indaceno`, `as-indaceno`) e da Tabela 2.8 (`1H-perimidina`, `tiantreno`, `fenoxatiina`).
- Locantes de átomos internos (`3a¹`) lidos nos prefixos, nos prefixos hidro e nos estereodescritores.
- Um sistema em que dois anéis compartilham mais de uma ligação não é fundido (P-25.0): `triciclo[4.4.1.1^1,5]dodecano` deixa de virar um nome de fusão inválido.
- Prefixos de anel com valência livre dupla (P-29.2): `ácido ciclo-hexilidenoacético`, `2-(piperidin-4-ilideno)etan-1-ol`, `ácido (9H-fluoren-9-ilideno)acético`.
- Escolha do local da base e dos componentes anexados (P-25.3.4.2.1–2) e ordem de citação pelos locantes dos heteroátomos: `ciclopenta[h]indeno[2,1-f]nafto[2,3-a]azuleno`, `2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]piridina`.
- Componentes idênticos de ordem superior e compostos (P-25.3.6): `ditieno[2′,3′:3,4;2″,3″:6,7]ciclo-hepta[1,2-d]imidazol`, `bis(pirimido[5′,4′:4,5]pirrolo)[2,3-c:3′,2′-e]piridazina`.
- Multiparente peri e com `bis(…)` (P-25.3.7): `antra[2,1,9-def:6,5,10-d′e′f′]di-isoquinolina`, `furo[3,2-b:4,5-b′]difurano`, `benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazol)`.
- Fundidos como grupo central multiplicativo: `2,2′-(naftaleno-2,6-di-il)di(etan-1-ol)`.

### Grafia

- Hífen do Acordo Ortográfico entre um multiplicador ou `ciclo` e o elemento que começa com h ou com a mesma vogal, como na tradução portuguesa das regras da IUPAC: `ciclo-hexano`, `ciclo-octano`, `di-ino`, `di-isoquinolina`, `tri-iodometano`, `tetra-azaciclododecano`, `bi-imidazol`, `di-hidroxi` (já eram assim `di-hidro` e `di-il`); `tetrail` passa a ser escrito sem hífen. As duas grafias continuam sendo lidas.

## 0.10.7

### Nomenclatura (pendências das fases A a D)

- Termos numéricos gerados pela regra de P-14.2.1 (antes uma tabela até 20): `henicosano`, `docosano`, `triacontano`, `ciclodocosano`, multiplicadores e `kis` até 40.
- Locantes de heteroátomos omitidos também nos heterociclos saturados com um só arranjo (`tetrazolidina`).
- Estereodescritores nos prefixos de anel (nicotina: `3-[(2S)-1-metilpirrolidin-2-il]piridina`; `ácido [(1S,2R)-2-metilciclo-hexil]acético`), nas unidades multiplicativas (`1,1′-oxibis{4-[(2S)-butan-2-il]benzeno}`) e no parente fundido (`(4aS,8aS)-8a-metilocta-hidronaftalen-2(1H)-ona`); prefixos com locante de letra (`4a-metil…`).
- Locantes compostos de ligações duplas em von Baeyer (P-31.1.4.2.4): `biciclo[4.2.0]oct-1(6)-eno`, antes recusado.
- Ésteres de polióis com grupo polivalente composto (P-65.6.3.3): `diacetato de oxidi(etano-2,1-di-ila)`, `diacetato de 1,2-fenilenodi(propano-3,1-di-ila)`.
- Grupos centrais multiplicativos com braços de vários grupos e com heteromonociclos: `2,2′-[oxibis(4,1-fenilenooxi)]di(etan-1-ol)`, `ácido 4,4′-[furano-2,5-di-ilbis(metileno)]dibenzoico`, `ácido 4,4′-(piperazina-1,4-di-il)dibenzoico`.
- Hidrocarbonetos fundidos com nome sistemático (P-25.1.2), construídos pela definição: poliacenos, polifenos (`tetrafeno`, `pentafeno`), polialenos (`octaleno`), polifenilenos e polinaftilenos.
- Nomes de fusão só de carbono, antes von Baeyer: `5H-benzo[7]anuleno`, `6,7,8,9-tetra-hidro-5H-benzo[7]anuleno`, `1H-ciclopenta[8]anuleno`, `dibenzo[a,e][8]anuleno`, `cicloocta[b]naftaleno`, `benzo[a]tetraceno`, `benzo[c]fenantreno`.
- Componentes anexados de ordem superior (P-25.3.4), com locantes com linha: `benzo[5,6]cicloocta[1,2-b]naftaleno`, `pirido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina`, `10H-furo[3′,2′:4,5]indeno[2,1-b]piridina`; os exemplos do Blue Book são lidos e gerados de volta iguais.
- Componente base de um sistema fundido: só o mais sênior por P-25.3.2.4 é tentado, com os critérios (g) e (j); antes, um sistema que precisava de componentes de ordem superior recebia um nome com base menos sênior. Um benzeno que pertence a um componente de nome próprio não forma nome benzo (P-25.3.5.4), qualquer que seja a ordem de enumeração.
- Sistemas peri-fundidos com átomos internos (P-25.3.3.3: locante do átomo periférico mais próximo com sobrescrito, `3a¹`): `pireno`, `1H-fenaleno`, `1H-fenalen-1-ona`, `perileno`, `coroneno`; também `piceno` (antes `benzo[a]criseno`).
- Leitura: o sufixo inglês `one` só é traduzido no fim de uma parte do nome; antes, `coroneno` era lido como `coronano`.
- Desempenho: a conferência de nomes não constrói mais os dígrafos CIP de ligações duplas sem E/Z possível (C=O) ou sem marcação de direção; um diácido simétrico levava 14 s.

## 0.10.6

### Nomenclatura (fase C: sistemas fundidos; fase D: von Baeyer e espiro)

- Hidretos fundidos (P-25.1.1, P-25.2.1) com numeração fixa: `naftaleno`, `antraceno`, `fenantreno`, `azuleno`, `1H-indeno`, `9H-fluoreno`, `criseno`, `pentaceno`; `1H-indol`, `quinolina`, `isoquinolina`, `9H-purina`, `9H-carbazol`, `acridina`, `9H-xanteno` e outros. Como parente (`naftalen-2-ol`, `quinolin-8-ol`, `ácido naftaleno-2-carboxílico`, `N-metilnaftalen-2-amina`) e como substituinte (`2-(naftalen-2-il)etan-1-ol`, `ácido (1H-indol-3-il)acético`, `ácido 2-(6-metoxinaftalen-2-il)propanoico`). Locantes de átomos de fusão (`4a`, `8a`).
- Hidrogenação (P-31.2, P-58.2): prefixos hidro e hidrogênio adicionado (`1,2,3,4-tetra-hidronaftaleno`, `deca-hidronaftaleno`, `2,3-di-hidro-1H-inden-1-ona`, `3,4-di-hidronaftalen-1(2H)-ona`, `antraceno-9,10-diona`, `ácido 1,3,4,5-tetra-hidronaftaleno-4a(2H)-carboxílico`). A escolha entre hidrogênio indicado, adicionado e prefixos hidro segue uma regra única, também para os heteromonociclos, conferida com os exemplos do Blue Book.
- Imidas fundidas como pseudocetonas (P-66.2.1): `2-fenil-1H-isoindol-1,3(2H)-diona`, `hexa-hidro-1H-isoindol-1,3(2H)-diona`; prefixo `1,3-dioxo-1,3-di-hidro-2H-isoindol-2-il`.
- Um sistema fundido saturado tem nome de fusão, não de von Baeyer (`deca-hidronaftaleno`, antes `biciclo[4.4.0]decano`).
- Fase C2, nomes de fusão sistemáticos de sistemas bicíclicos (P-25.2.2.4, P-25.3): nomes benzo (`1-benzofurano`, `1,3-benzotiazol`, `1H-1,3-benzimidazol`, `2H-1-benzopiran-2-ona`, `2,3-di-hidro-1,4-benzodioxina`) e de dois componentes (`tieno[2,3-b]piridina`, `1H-pirrolo[2,3-b]piridina`, `imidazo[1,2-a]piridina`, `pirido[2,3-d]pirimidina`, `[1,2,4]triazolo[4,3-a]piridina`), gerados e lidos, com a numeração do sistema fundido (P-25.3.3). Naftiridinas com nome retido (`1,5-naftiridina`).
- Nomes de fusão de três ou mais anéis (P-25.3.1 a P-25.3.5), com a numeração pela orientação do sistema no plano: `dibenzo[b,d]furano`, `9H-pirido[3,4-b]indol`, `benzo[g]quinolina`, `nafto[2,1-b]furano`, `[1]benzofuro[2,3-b]piridina`, `7H-furo[3,2-g][1]benzopiran-7-ona`, `10,11-di-hidro-5H-dibenzo[b,f]azepina`; nomes de multiparente (`benzo[1,2-b:4,5-b′]difurano`). Nomes retidos: fenantrolinas (`1,10-fenantrolina`), `10H-fenotiazina`, `10H-fenoxazina`.
- Heterociclos saturados com nome retido (P-22.2.1): `piperazina`, `morfolina`, `tiomorfolina`, `imidazolidina`, `pirazolidina` (antes `1,4-diazinano`, `1,4-oxazinano`…).
- Anéis ligados por um heteroátomo a um anel parente (`ácido 4-(piperidin-1-il)benzoico`, clozapina `8-cloro-11-(4-metilpiperazin-1-il)-5H-dibenzo[b,e][1,4]diazepina`).
- Sufixos em nitrogênio de anel (`ácido pirrolidina-1-carboxílico`, `piperidina-1-carboxamida`, carbamazepina `5H-dibenzo[b,f]azepina-5-carboxamida`) e N-acilas como pseudocetonas (`1-(piperidin-1-il)etan-1-ona`, `di(1H-imidazol-1-il)metanona`).
- Von Baeyer (P-23) como hidreto parental completo: pontes secundárias dependentes, heteroátomos, insaturação, sufixos, prefixos e estereodescritores (`1,7,7-trimetilbiciclo[2.2.1]heptan-2-ona`, `biciclo[2.2.1]hepta-2,5-dieno`, `triciclo[3.3.1.1^3,7]decan-1-amina`), e como substituinte (`biciclo[2.2.1]hept-5-en-2-il`).
- Espiro de monociclos (P-24.2): `espiro[4.5]decano`, `dispiro[4.1.4^7.2^5]tridecano`, `1,4-dioxaespiro[4.5]decan-8-ona`, `espiro[4.5]dec-6-eno`, também como substituinte.
- Biblioteca: sete nomes IUPAC guardados à mão estavam defasados e foram alinhados aos PINs que o algoritmo gera (cafeína `1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona`, cujo nome antigo nem era lido; `formonitrila`, `N-fenilacetamida`, `N-(4-hidroxifenil)acetamida`, `ácido oxálico`, `1,1′-bifenila`, `triciclo[3.3.1.1^3,7]decano`).
- Código: `ring-systems.js` substituído por `von-baeyer.js`, `spiro.js` e `ring-system-hydrides.js`; o nomeador avulso de von Baeyer (só alquilas e halogênios, sem sufixo) e seu leitor saíram, e esses sistemas passaram pelo mecanismo substitutivo geral.
- Código: removidos três leitores e um gerador antigos de heterociclos, redundantes com a gramática substitutiva (`readHeterocycleName`, `parseSystematicHantzschName`, `readMancudeHeteromonocycleName`, `nameMancudeHeteromonocycle`).
- A conferência dos nomes compara a estrutura sem depender da forma de Kekulé desenhada também em anéis parcialmente hidrogenados.

## 0.10.5

### Nomenclatura (fase A: acíclicos)

- Poliaminas e poliamidas com locantes N sobrescritos (P-62.2.4, P-66.1.1.3): `N¹,N¹-dimetiletano-1,2-diamina`, `N¹-(2-aminoetil)etano-1,2-diamina` (antes nome multiplicativo, que não é o preferido), `N⁴,2-dimetilpentano-2,4-diamina`, `N¹,N⁵-dimetilpentanodiamida`. Cerca de mil poliaminas do retrato ganharam nome.
- Escolha entre cadeias candidatas empatadas pelos critérios da P-45: menores locantes, ordem de citação e ordem alfanumérica (P-45.5). Alguns nomes mudaram para a forma correta: `1-(2-hidroxietoxi)etan-1-ol` (antes `2-(1-hidroxietoxi)etan-1-ol`), `N-(2-cloroetil)-2-etoxietan-1-amina`, `1-[(propan-2-il)oxi]propano`.
- Ésteres de diácidos e poliácidos (P-65.6.3.3.2): `butanodioato de dimetila`, `butanodioato de etila e metila`, `butano-1,1,3-tricarboxilato de 1,1-dietila e 3-metila`; de polióis (P-65.6.3.3.3.1): `diacetato de etano-1,2-di-ila`, `triacetato de propano-1,2,3-tri-ila`, `diacetato de 1,4-fenileno`; com vários componentes (P-65.6.3.3.4.2): `butanodioato de 2-(acetiloxi)etila e metila`, `3-(benzoiloxi)benzoato de fenila`. Organilas de anel também: `acetato de fenila`.
- Prefixos `carboxi`, `metoxicarbonil`, `fenoxicarbonil`, `carbamoil`, `(dimetilcarbamoil)`, `carbonocloridoil` (antes `[metoxi(oxo)metil]`, `[amino(oxo)metil]`), `fenoxi` e `(N-metilacetamido)`.

### Nomenclatura (fase B: multiplicativa)

- Grupos centrais compostos (P-15.3.1.2): `1,1′-[oxibis(metileno)]dibenzeno` (antes `[(fenilmetoxi)metil]benzeno`), `1,1′-[etano-1,2-di-ilbis(oxi)]dibenzeno`, `1,1′-[oxidi(etano-2,1-di-il)]dibenzeno`, `4,4′-[1,4-fenilenobis(oxi)]difenol`.
- Grupos centrais substituídos: `4,4′-(2,2-dimetilpropano-1,3-di-il)difenol`, `4,4′-(clorometileno)difenol`.
- Estereodescritores (P-93.5): `1,1′-[(1E)-eteno-1,2-di-il]dibenzeno` (estilbeno), `(2S,2′S)-4,4′-oxidi(butan-2-ol)`, `(2R,2′S)-4,4′-oxidi(butan-2-ol)`.
- Unidades com locantes N (P-15.3.2.2): `3,3′-sulfanodi-ilbis(N,N-dimetilpropanamida)`, `N¹,N¹′-metilenodi(benzeno-1,4-diamina)`, `N,N′-[oxidi(4,1-fenileno)]diacetamida`, `2,2′-oxibis(N,N-dimetiletan-1-amina)`.
- Ésteres de polióis com grupo substituído: `diacetato de 2-hidroxipropano-1,3-di-ila`, `diacetato de 2-oxopropano-1,3-di-ila`. Com grupo polivalente composto (`CC(=O)OCCOCCOC(=O)C`), o nome continua recusado até a forma ser confirmada no Blue Book.
- Os nomes de fragmentos (amidas dos prefixos acilamino) são memorizados pela estrutura, com reaproveitamento só após confirmar a equivalência; sem isso, o desempate da P-45 renomearia os mesmos fragmentos a cada nível de um peptídeo.
- No retrato completo, comparado com a 0.10.4: 24 959 de 25 681 estruturas com nome (antes 22 829), nenhum nome perdido, 341 nomes corrigidos.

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
