<h1><picture><source media="(prefers-color-scheme: dark)" srcset="assets/logo-dark.svg"><img src="assets/logo.svg" alt="Moleculário" height="44"></picture></h1>

Editor molecular que roda no navegador.

**[Abrir o Moleculário](https://duboso.github.io/moleculario/)**

![O Moleculário com a cafeína: fórmula estrutural e nome IUPAC no editor 2D, à esquerda, e o modelo de bolas e bastões no visualizador 3D, à direita](assets/screenshot.png)

## Nomenclatura IUPAC em português

O Moleculário tem um algoritmo próprio de nomenclatura. Ele não procura o nome no PubChem nem em outra base: constrói-o a partir do desenho, no seu navegador, pelas recomendações da IUPAC (o _Blue Book_, de 2013, e, na ausência de recomendações nele, o _Red Book_, de 2005). Por isso também nomeia moléculas que não estão em nenhum catálogo. A grafia em português é nossa, não oficial, e os nomes das substâncias nascem em português (em nenhum momento o nome é gerado em inglês e depois traduzido, ou coisa do tipo). Tentamos nos basear em versões brasileiras das normas da IUPAC, mas não há tradução da versão atual do _Blue Book_, e as traduções antigas possuem muitas limitações (considerando as normas atuais). **Até onde sabemos, é o primeiro app brasileiro gratuito com algoritmo próprio de nomenclatura IUPAC em português.**

| Estrutura (SMILES)                            | Nome gerado                                              |
| --------------------------------------------- | -------------------------------------------------------- |
| `CN1CCC[C@H]1c1cccnc1` (nicotina)             | 3-[(2*S*)-1-metilpirrolidin-2-il]piridina                |
| `C[C@@]12CC[C@@H](C1(C)C)C[C@@H]2O` (borneol) | (1*R*,2*S*,4*R*)-1,7,7-trimetilbiciclo[2.2.1]heptan-2-ol |
| `O=C1CCC2(CC1)OCCO2`                          | 1,4-dioxaespiro[4.5]decan-8-ona                          |
| `c1ccc2c(c1)oc1ncccc12`                       | [1]benzofuro[2,3-_b_]piridina                            |
| `OP(=O)(O)CP(=O)(O)O`                         | ácido metilenobis(fosfônico)                             |

- **Nos dois sentidos:** o app também lê um nome IUPAC e desenha a estrutura.
- **Nomes conferidos:** cada nome gerado é lido de volta e só aparece se reconstruir a mesma molécula.
- **Sem chute:** quando a estrutura exige uma regra que ainda falta, o app não dá o nome.

## Do nome aos átomos

Passe o mouse sobre um trecho do nome, e os átomos que ele nomeia se acendem no desenho. No celular, basta tocar no trecho. Assim dá para ver de onde vem cada parte do nome, como neste do ibuprofeno:

<p align="center"><img src="assets/name-highlight.gif" alt="Animação do editor com o ibuprofeno: o mouse percorre o nome ácido 2-[4-(2-metilpropil)fenil]propanoico e, a cada trecho, os átomos correspondentes se acendem em verde no desenho. Em “fenil”, por exemplo, acende-se o anel" width="560"></p>

## O que mais ele faz

- **Editor 2D:** todos os elementos, ligações simples, duplas e triplas, cunhas para a estereoquímica, anéis, cadeias, cargas, radicais e pares de elétrons livres. O desenho pode ser reorganizado automaticamente.
- **Busca:** digite um nome comum (`cafeína`), um nome IUPAC (`propan-2-ol`) ou um SMILES (`CC(=O)O`), e a estrutura é desenhada.
- **Legenda:** junto do nome IUPAC, a fórmula molecular, a massa molar e, quando o app o conhece, o nome comum.
- **Visualizador 3D:** modelo em bolas e bastões, bastões, esferas ou fios. Mostra ângulos de ligação, dipolos, pares de elétrons livres, o nome da geometria (VSEPR) em moléculas com um único átomo central, grupo pontual, planos de simetria, mapa de potencial eletrostático e vibrações animadas, e tem modo anaglifo para óculos vermelho/ciano. Aqui, os três planos de simetria do ciclo-hexano em cadeira:

<p align="center"><img src="assets/cyclohexane-symmetry.png" alt="Modelo 3D do ciclo-hexano em cadeira com os planos de simetria ativados: três planos verdes translúcidos se cruzam no eixo da molécula" width="420"></p>

- **Exportação:** SVG e PNG do desenho 2D, com ou sem legenda; PNG e GIF animado do modelo 3D; cópia do SMILES da estrutura. Este é o PNG com legenda da cafeína:

<p align="center"><img src="assets/caffeine.png" alt="Imagem exportada pelo app: a fórmula estrutural da cafeína e, embaixo, o nome IUPAC 1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona, o nome comum, a fórmula molecular C₈H₁₀N₄O₂ e a massa molar, 194,19 g/mol" width="540"></p>

E este é o GIF, com a molécula vibrando enquanto dá uma volta:

<p align="center"><img src="assets/caffeine.gif" alt="GIF exportado pelo app: o modelo 3D de bolas e bastões da cafeína gira uma volta completa enquanto os átomos vibram" width="431"></p>

Funciona no computador e no celular.

## Acessibilidade

Além de poder ser usado pelo teclado, o app tem suporte a leitores de tela, movimento reduzido e alto contraste. Esses recursos ainda precisam ser testados na prática, com leitores de tela e usuários reais.

## Como usar

Abra a [versão publicada](https://duboso.github.io/moleculario/), sem instalar nada. Para usar sem internet, baixe o [`index.html`](index.html) e abra-o num navegador moderno: o app inteiro está nesse arquivo.

## Privacidade

Todo o cálculo é feito no seu navegador. O app não coleta nem envia dados ou estruturas. O desenho não fica guardado: ao recarregar a página, o editor volta vazio.

## Limitações

- **Nomes:** a cobertura do Blue Book ainda é parcial. Um nome gerado sempre descreve a molécula desenhada, mas em alguns casos não é o preferido pela IUPAC. A forma em português não é uma tradução oficial.
- **Tamanho:** o desenho e a busca aceitam até 300 átomos, sem contar os hidrogênios implícitos, e a busca, até 2 000 caracteres. O nome sai para moléculas de até 100 carbonos, se o cálculo terminar em 15 segundos. Contando os hidrogênios, o modelo 3D vai até 350 átomos, o mapa de potencial até 180 e as vibrações até 90.
- **Hidratos e adutos:** o app trata como hidrato ou aduto quaisquer moléculas diferentes desenhadas lado a lado, mesmo que sejam só uma mistura. Um par de enantiômeros (racemato) fica sem nome.
- **Estereoquímica:** a quiralidade axial, como a de alenos e bifenilas, e a geometria dos complexos não são representadas.
- **SMILES:** toda a sintaxe do OpenSMILES é lida. Mapas de átomos e quiralidade que não seja a tetraédrica (`@SP`, `@TB`, `@OH`) são ignorados, com um aviso. Boa parte dos metais ainda fica sem nome.
- **3D:** a geometria, as cargas e o potencial eletrostático são aproximações. As vibrações são qualitativas, sem frequências espectroscópicas.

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

Fontes, métodos e avisos de terceiros estão em **Créditos**, no próprio app.

O código do projeto está sob a licença [BSD 3-Clause](LICENSE). A fonte Source Serif 4, usada no logo e no nome das moléculas, está sob a SIL Open Font License 1.1.
