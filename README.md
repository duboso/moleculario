<h1><picture><source media="(prefers-color-scheme: dark)" srcset="assets/logo-dark.svg"><img src="assets/logo.svg" alt="moleculário" height="44"></picture></h1>

**[Abrir o _moleculário_](https://duboso.github.io/moleculario/)**

![O **_moleculário_** com o octa-heliceno, oito anéis em hélice: a fórmula estrutural em perspectiva, com linhas mais grossas nas ligações à frente, e o nome IUPAC no editor 2D, à esquerda, e o modelo de bolas e bastões no visualizador 3D, à direita](assets/screenshot.png)

## Sobre o app

Olá, tudo bem? Sou professor de Química e, há muito tempo, sentia falta de um app como o **_moleculário_**, com toda a sua funcionalidade e, ainda por cima, grátis (sem anúncios!) e de código aberto. Com a chegada das IAs, vi a oportunidade de tirar esse app do papel. Assim nasceu o **_moleculário_**: um app feito por um professor, para outros professores e estudantes, pensando no uso em sala de aula e como apoio de forma geral.

Esse app está sendo desenvolvido por mim em parceria com algumas IAs. A principal hoje é o Claude (Opus 5.6 e 5.5, e Sonnet 5.5), mas já usei também o GPT (6.2 Sol e 6 Luna), e um pouquinho do Gemini (4 Hydrogen). Falo de desenvolvimento _em parceria_ porque as IAs desempenham um papel extremamente importante aqui (sei apenas o básico de programação e não sou capaz de programar um app como esse).

Enfim, espero que o app seja útil a todos os profs e estudantes de Química. Se você sentir falta de algo, ou perceber que algo poderia estar melhor, pode abrir uma _issue_ aqui que eu olharei assim que possível.

## Nomenclatura IUPAC em português

O **_moleculário_** tem um algoritmo próprio de nomenclatura. Ele não procura o nome no PubChem nem em outra base: constrói-o a partir do desenho, no seu navegador, pelas recomendações da IUPAC (o _Blue Book_, de 2013, e, na ausência de recomendações nele, o _Red Book_, de 2005). O inverso também funciona: se você buscar por um nome (conforme as recomendações da IUPAC), ele desenha a molécula para você. **Até onde sei, é o primeiro app brasileiro gratuito com algoritmo próprio de nomenclatura IUPAC em português.**

Eu tentei usar a edição PT-BR do _Blue Book_ como referência (o que facilitaria muito o trabalho), mas _não existe_ uma edição brasileira da versão mais recente dele (que é de 2013!) e, considerando o _Blue Book_ atual, a última edição brasileira possui muitas limitações, então estou me baseando nas referências originais, em inglês. Por isso, a grafia em português não é oficial (mas estou dando o meu melhor).

A propósito, até onde vai o meu conhecimento, **essa é também a primeira tentativa de uma localização das recomendações mais recentes de nomenclatura orgânica da IUPAC** (que, novamente, são de 2013!). Por conta disso, alguns nomes podem estar diferentes do que você espera, mas na maioria das vezes é porque as normas que você conhece estão desatualizadas. Por exemplo: desde 2013, a cadeia principal em hidrocarbonetos insaturados é a que possui _mais átomos de carbono_, independentemente de possuir ou não uma insaturação. Enfim, estou (junto das IAs) me esforçando para chegar a uma grafia bacana em português, mas isso é trabalhoso e tem levado muito tempo, então não sei quando o app será concluído, mas sei que não é tão cedo (seria mais simples pedir para alguma IA fazer isso por conta própria, mas eu já peguei várias decisões estranhas e nomes esquisitos gerados por elas, então isso _não é uma opção_). De qualquer forma, a versão atual do app já é bastante usável (mas não exatamente confiável... aguarde próximas atualizações). Veja um exemplo de nome _nada trivial_ gerado pelo app:

<p align="center"><img src="assets/dorzolamida.png" alt="Imagem exportada pelo app: a fórmula estrutural da dorzolamida, com dois anéis fundidos e duas cunhas, e, embaixo, o nome IUPAC (4S,6S)-4-(etilamino)-6-metil-7,7-dioxo-4,5,6,7-tetra-hidro-7λ⁶-tieno[2,3-b]tiopirano-2-sulfonamida, o nome comum, a fórmula molecular C₁₀H₁₆N₂O₄S₃ e a massa molar, 324,43 g/mol" width="800"></p>

**Exemplos de nomes gerados pelo app:**

| Estrutura (SMILES)                                                       | Nome gerado                                                                                                                |
| ------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| `Cn1cnc2c1c(=O)n(C)c(=O)n2C` (cafeína)                                   | 1,3,7-trimetil-3,7-di-hidro-1*H*-purina-2,6-diona                                                                          |
| `CC(C)Cc1ccc(cc1)C(C)C(=O)O` (ibuprofeno)                                | ácido 2-[4-(2-metilpropil)fenil]propanoico                                                                                 |
| `CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O` (penicilina G) | ácido (2*S*,5*R*,6*R*)-6-(2-fenilacetamido)-3,3-dimetil-7-oxo-4-tia-1-azabiciclo[3.2.0]heptano-2-carboxílico               |
| `CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5` (morfina)     | (4*R*,4a*R*,7*S*,7a*R*,12b*S*)-3-metil-2,3,4,4a,7,7a-hexa-hidro-1*H*-4,12-metano[1]benzofuro[3,2-_e_]isoquinolina-7,9-diol |
| `COC1=CC(=O)C[C@@H](C)[C@]12Oc1c(Cl)c(OC)cc(OC)c1C2=O` (griseofulvina)   | (1′_S_,6′_R_)-7-cloro-6′-metil-2′,4,6-trimetoxi-3*H*-espiro[[1]benzofurano-2,1′-ciclo-hexan]-2′-eno-3,4′-diona             |
| `C1=S=CC2=CSC=C12`                                                       | 2λ⁴δ²-tieno[3,4-_c_]tiofeno                                                                                                |
| `CC1=CC=CC=C2C(C)=CC=CC=C12`                                             | 1,6-dimetil-Δ¹-heptaleno                                                                                                   |

- **Nos dois sentidos:** o app lê um nome IUPAC e desenha a estrutura, e lê o desenho e dá o nome IUPAC.
- **Nomes conferidos:** cada nome gerado é lido de volta e só aparece se reconstruir a mesma molécula (o que falha se houver um bug nos dois caminhos, mas já é algo).

## Do nome aos átomos

Passe o mouse sobre um trecho do nome, e os átomos que ele nomeia se acendem no desenho. No celular, basta tocar no trecho. Assim dá para ver de onde vem cada parte do nome, como neste do ibuprofeno:

<p align="center"><img src="assets/name-highlight.gif" alt="Animação do editor com o ibuprofeno: o mouse percorre o nome ácido 2-[4-(2-metilpropil)fenil]propanoico e, a cada trecho, os átomos correspondentes se acendem em verde no desenho. Em “fenil”, por exemplo, acende-se o anel" width="560"></p>

## O que mais ele faz

- **Editor 2D:** todos os elementos, grupos R (R, R¹, R² etc., para representar substituintes quaisquer), ligações simples, duplas e triplas, cunhas para a estereoquímica, anéis, cadeias, cargas, radicais, pares de elétrons livres e, se quiser, todos os hidrogênios e a deslocalização de elétrons (ressonância), que aparece também no 3D. O desenho pode ser reorganizado automaticamente.
- **Busca:** digite um nome comum (`cafeína`), um nome IUPAC (`propan-2-ol`), uma fórmula (`H2SO4`) ou um SMILES (`CC(=O)O`), e a estrutura é desenhada.
- **Legenda:** junto do nome IUPAC, a fórmula molecular, a massa molar e, quando o app o conhece, o nome comum.
- **Configuração E/Z:** Ao desenhar uma ligação dupla, a configuração (_E_ ou _Z_) já aparece no nome, de acordo com a posição dos átomos no desenho. Se você mover um átomo para o outro lado da ligação, o nome muda junto. Se mover de volta, ele volta também:

<p align="center"><img src="assets/ez-configuration.gif" alt="Animação do editor: um clique na ligação central do butano a transforma em dupla, e o nome passa a (2E)-but-2-eno. O mouse arrasta um CH₃ para o outro lado da dupla, e o nome muda para (2Z)-but-2-eno; arrastado de volta, muda para (2E)-but-2-eno" width="520"></p>

- **Perspectiva:** gaiolas e outros anéis que não cabem bem no plano são desenhados como vistos em 3D, com linhas mais grossas no que está à frente e interrompidas no que passa atrás. Aqui, duas ligações pelo meio do ciclo-hexano fecham a gaiola do biciclo[2.2.1]heptano (se preferir o desenho no plano, desligue a opção **Perspectiva**):

<p align="center"><img src="assets/automatic-perspective.gif" alt="Animação do editor: a partir do ciclo-hexano, o mouse desenha uma ligação do vértice de cima até o centro do anel e outra do centro até o vértice de baixo. Ao fechar a gaiola, o desenho muda para a perspectiva, com linhas mais grossas à frente, e o nome passa a biciclo[2.2.1]heptano" width="520"></p>

- **Visualizador 3D:** modelo em bolas e bastões, bastões, esferas ou fios. Mostra ângulos de ligação, dipolos, pares de elétrons livres, o nome da geometria (VSEPR) em moléculas com um único átomo central, grupo pontual, planos de simetria e vibrações animadas, e tem modo anaglifo para óculos vermelho/ciano. Aqui, os três planos de simetria do ciclo-hexano em cadeira:

<p align="center"><img src="assets/cyclohexane-symmetry.png" alt="Modelo 3D do ciclo-hexano em cadeira com os planos de simetria ativados: três planos verdes translúcidos se cruzam no eixo da molécula" width="420"></p>

- **Mapa de potencial eletrostático:** mostra onde a molécula é mais negativa (vermelho) e mais positiva (azul). O algoritmo é próprio: estima as cargas dos átomos pela geometria 3D, com parâmetros ajustados a cálculos quânticos (B3LYP/6-31G\*) de 394 moléculas e íons pequenos, feitos com o programa [PySCF](https://pyscf.org). O método em que ele se baseia, a equalização da eletronegatividade, é publicado; as referências estão dentro do app, em **Sobre o app**. O mapa costuma acertar qualitativamente, mas não quantitativamente: em moléculas sem carga fora do ajuste, o sinal (negativo ou positivo) está certo em 99% dos pontos em que o potencial não é quase zero, mas o erro típico é de 28% do valor típico do potencial (19 de 67 kJ/mol). Este é o mapa do ácido acético:

<p align="center"><img src="assets/acetic-acid-potential.png" alt="Mapa de potencial eletrostático do ácido acético no visualizador 3D: uma superfície lisa em volta da molécula, laranja no oxigênio da carbonila, azul no hidrogênio do OH e verde-azulada no CH₃, com a escala de −160 a +160 kJ/mol" width="420"></p>

- **Elétrons como ondas:** neste estilo, o modelo 3D troca os bastões por uma nuvem, que mostra a densidade dos orbitais ocupados. Ela pode aparecer inteira, com a parte π colorida ou com os orbitais σ e π separados. Os pares livres aparecem como gotas ou dentro da nuvem (se você desligar a opção **Pares livres**). A forma é aproximada: vem do método de Hückel estendido, com parâmetros ajustados a cálculos quânticos (B3LYP/def2-SVP) feitos com o [PySCF](https://pyscf.org). Em 138 moléculas e íons, parte deles usada também no ajuste, a nuvem tem em média cerca de 90% do volume em comum com a do cálculo quântico. Aqui, o benzeno, com a parte π da nuvem em magenta e o resto em azul:

<p align="center"><img src="assets/benzeno-eletrons-como-ondas.png" alt="Modelo 3D do benzeno, um pouco inclinado, em fundo escuro, no estilo Elétrons como ondas: uma nuvem translúcida envolve todos os átomos, magenta sobre o anel e azul em volta dos hidrogênios" width="420"></p>

- **Vibração molecular:** os átomos do modelo 3D oscilam conforme os modos de vibração da molécula, todos juntos ou um de cada vez. Dá para ajustar a amplitude, a velocidade e o quanto as frequências se igualam (para ficar mais fácil de visualizar). Os modos são aproximados: o app trata as ligações e os ângulos como molas. Aqui, a cafeína vibra enquanto dá uma volta, em um GIF exportado pelo próprio app:

<p align="center"><img src="assets/caffeine.gif" alt="GIF exportado pelo app: o modelo 3D de bolas e bastões da cafeína gira uma volta completa enquanto os átomos vibram" width="431"></p>

- **Exportação:** SVG e PNG do desenho 2D, com ou sem legenda; PNG e GIF animado do modelo 3D; cópia do SMILES da estrutura. Este é o PNG com legenda da cafeína:

<p align="center"><img src="assets/caffeine.png" alt="Imagem exportada pelo app: a fórmula estrutural da cafeína e, embaixo, o nome IUPAC 1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona, o nome comum, a fórmula molecular C₈H₁₀N₄O₂ e a massa molar, 194,19 g/mol" width="540"></p>

## Acessibilidade

Além de poder ser usado pelo teclado (a lista de atalhos está dentro do app, em **Sobre o app**), o app tem suporte a leitores de tela, movimento reduzido e alto contraste. O mapa de potencial tem uma opção de cores para daltônicos. Esses recursos ainda precisam ser testados na prática, com leitores de tela e usuários reais.

## Como usar

Abra a [versão publicada](https://duboso.github.io/moleculario/), sem instalar nada. Para usar sem internet, baixe o [`index.html`](index.html) e abra-o num navegador moderno: o app inteiro está nesse arquivo.

## Privacidade

O app roda inteiro no seu navegador, e está todo contido no index.html. Se você preferir, pode até baixar esse arquivo e usar _sem internet_. O app não coleta nem envia dados ou estruturas. A última molécula aberta e algumas opções (os pares livres, as cargas automáticas, o modo escuro, o estilo e o fundo do 3D, as cores para daltônicos) ficam guardadas no seu navegador, só neste aparelho, e voltam quando você abre o app de novo. Fica guardado também que o app já foi aberto, porque só na primeira vez ele começa com uma molécula de exemplo. Para não deixar a molécula guardada, limpe o editor antes de fechar.

## Limitações

- **Nomes:** a cobertura do Blue Book ainda é parcial. A forma em português não é uma tradução oficial.
- **Misturas:** moléculas lado a lado recebem nome de hidrato ou aduto, mesmo que sejam só uma mistura. Racematos ficam sem nome.
- **Estereoquímica:** a quiralidade axial (alenos, bifenilas) e a geometria dos complexos não são representadas. No SMILES, a quiralidade não tetraédrica e os mapas de átomos são ignorados, com um aviso, menos os dos grupos R (`[*:1]` é o R¹).
- **Grupos R:** uma estrutura com eles não tem nome, massa, simetria, vibrações, mapa de potencial nem nuvem dos elétrons.
- **3D:** geometria, cargas, potencial, nuvem dos elétrons e vibrações são aproximados. O mapa de potencial tem parâmetros para H, B, C, N, O, F, Si, P, S, Cl, Br e I; nos outros elementos, conta só a carga formal. O estilo **Elétrons como ondas** não funciona com hélio, neônio, argônio, ítrio, lantanídeos nem com os elementos a partir do polônio. Compostos inorgânicos aparecem em arranjos prováveis, não nas estruturas medidas, e sem a rede cristalina.
- **Tamanho:** até 300 átomos no desenho, sem os hidrogênios implícitos. Contando todos: 350 no 3D, 180 no mapa e 90 nas vibrações. O nome vai até 100 carbonos, e cada cálculo, até 15 segundos.

Os resultados servem para estudo e ilustração; não substituem programas de química computacional validados.

## Desenvolvimento

O código-fonte fica em `src/`, e o `index.html` da raiz é gerado a partir dele. É preciso o Node.js 22 ou mais recente.

```sh
npm ci
npm run build   # gera o index.html
```

Os testes não estão neste repositório.

As mudanças de cada versão estão em [CHANGELOG.md](CHANGELOG.md).

## Créditos e licença

Fontes, métodos e avisos de terceiros estão em **Sobre o app**, no próprio app.

O código do projeto está sob a licença [BSD 3-Clause](LICENSE). A fonte Source Serif 4, usada no logo e no nome das moléculas, está sob a SIL Open Font License 1.1. Também têm licença própria alguns ícones (Lucide e Feather), os parâmetros da nuvem de elétrons, que partiram da tabela do [YAeHMOP](https://github.com/greglandrum/yaehmop) (BSD de 2 cláusulas), e a rigidez das ligações e dos ângulos na animação das vibrações, adaptada do campo de força [OpenFF Sage](https://github.com/openforcefield/openff-forcefields), sob a [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Os avisos estão dentro do aplicativo, em **Sobre o app**.
