# Guia de desenvolvimento

O projeto mantém duas formas do app:

- O código-fonte fica em `src/`, dividido por assunto para facilitar a leitura e a manutenção.
- O `index.html` na raiz é o arquivo pronto para distribuição e publicação. O navegador carrega esse arquivo sozinho; não precisa de Node.js nem de um servidor de módulos.

## Onde encontrar cada parte

| Caminho | O que contém |
| --- | --- |
| `src/app.js` | Interface, eventos e coordenação entre as partes do app |
| `src/modules/graph.js` | Operações do grafo molecular e validação |
| `src/modules/chemistry.js` | Regras de valência e cargas |
| `src/modules/nomenclature.js` | Ponto de entrada da nomenclatura IUPAC (leitura e geração de nomes) |
| `src/modules/nomenclature/` | Implementação da nomenclatura, em camadas (ver abaixo) |
| `src/modules/geometry.js`, `math3d.js`, `vibrations.js` | Geometria 2D/3D e vibrações |
| `src/modules/potential.js`, `smiles.js`, `constants.js` | Potencial eletrostático, SMILES e valores comuns |
| `src/workers/` | Código dos workers de cálculo, potencial e GIF |
| `src/index.template.html` | HTML e estilos usados como base para gerar a página |
| `scripts/build.mjs` | Junta a aplicação e os workers no HTML e recalcula o hash CSP |
| `tests/` | Verificações das rotinas extraídas e do HTML gerado |
| `index.html` | Arquivo final que o GitHub Pages publica |

Edite os arquivos de `src/` e `scripts/`, não o JavaScript embutido em `index.html`. O HTML da raiz é recriado durante o build.

## Nomenclatura IUPAC

A nomenclatura segue o Blue Book da IUPAC (recomendações de 2013), sempre por regras gerais. Quando uma estrutura exige uma regra ainda não implementada, o nome é recusado (`null`), nunca inventado. Todo nome gerado só é aceito se, lido de volta, reconstruir a mesma estrutura.

| Arquivo em `src/modules/nomenclature/` | Papel |
| --- | --- |
| `naming.js` | Entradas: escolhe a operação de nomenclatura e confere o nome pela releitura |
| `perception.js` | Vista da molécula e percepção dos grupos característicos |
| `principal-group.js` | Grupo característico principal (P-41) e sua forma de sufixo |
| `parent-hydride.js` | Escolha do hidreto parental: componente, anel ou cadeia (P-44); modelo do hidreto e numerações que ele admite |
| `ring-perception.js` | Percepção de anéis: ligações de anel, sistemas de anéis, posto, átomos espiro, anel mancude/benzeno |
| `numbering.js` | Regras de numeração (P-31) |
| `substituents.js` | Prefixos substituintes descritos a partir da estrutura |
| `name-tree.js` | Prefixos como árvore (alquila, anel, alcóxi, amino, acila…), sua grafia e as regras de citação (P-16, P-14.5) |
| `substitutive.js` | Nomenclatura substitutiva: encadeia as etapas e monta a descrição do nome |
| `render.js` | Escreve o nome a partir da descrição |
| `substitutive-grammar.js` | Gramática do hidreto parental e do sufixo: radical, insaturação, vogal de ligação, sufixo e locantes implícitos |
| `parser.js`, `graph-builder.js` | Leitura de nomes (um leitor por operação de nomenclatura) e construção da estrutura a partir da descrição |
| `suffixes.js` | Tabela única dos sufixos (`IUPAC_SUFFIX_FORMS`): classe P-41, forma de citação, grafia, estrutura e propriedades de cada um |
| `lexicon.js`, `prefixes.js` | Raízes, prefixos, nomes retidos e a gramática dos prefixos |
| `functional-class.js`, `replacement.js`, `ring-systems.js` | Ésteres, anidridos e imidas; nomenclatura de substituição; heterociclos e von Baeyer |
| `cip.js` | Descritores estereoquímicos CIP |
| `verification.js` | Contabilidade de átomos e ligações e equivalência de grafos |

O gerador e o leitor compartilham a mesma descrição de um nome substitutivo (hidreto parental, sufixo, prefixos e estereodescritores): `renderSubstitutiveName` a escreve e `buildSubstitutiveStructure` reconstrói a estrutura a partir dela. Os dados de sufixos, nomes retidos e prefixos ficam em tabelas únicas, usadas pelos dois lados.

Os prefixos da descrição são árvores (`name-tree.js`): um prefixo é descrito pelo que o compõe (uma alquila pelo comprimento, pelo locante da valência livre e pelos próprios prefixos; um alcóxi pela sua alquila; um amino pelos substituintes do N), e a grafia sai de um único lugar, com as regras de parênteses e multiplicadores. As mesmas árvores servem aos dois sentidos: o gerador as constrói a partir da estrutura (`substituents.js`), o leitor as lê do nome (`readPrefixTree`, em `prefixes.js`) e o montador as transforma em átomos (`addPrefix`, em `graph-builder.js`), por tipo de nó. A estrutura dos prefixos simples fica numa tabela (`IUPAC_SIMPLE_PREFIX_STRUCTURES`), no mesmo formato da tabela de sufixos.

O leitor de nomes (`parseIUPACName`) separa os estereodescritores e os prefixos de N e tenta, em ordem, um leitor por operação de nomenclatura (`NAME_READERS`: nomes retidos, substituição esquelética, N-acilamidas, anidridos, haletos de acila, von Baeyer, ésteres, heterociclos, substitutivos). Cada leitor devolve `undefined` quando o nome não tem a sua forma, `null` quando tem mas não descreve estrutura válida, ou a estrutura. A parte final de um nome substitutivo (radical, insaturação, sufixo) é lida pela gramática de `substitutive-grammar.js`, comentada no topo do arquivo; novos hidretos parentais entram como novos radicais com seus campos (`namedSaturation`, `finalVowel`, `positionsEquivalent`), sem novo código de leitura.

Cada sufixo pertence a uma classe de grupo característico (P-41) e tem uma forma de citação. Uma classe com carbono tem duas formas: a que inclui o carbono do fim da cadeia (`-oico`, `-al`, `-amida`, `-nitrila`) e a que acrescenta o próprio carbono ao parente (`-carboxílico`, `-carbaldeído`, `-carboxamida`, `-carbonitrila`). A forma ligada é usada por uma regra geral quando o grupo está ligado a um anel ou quando há mais grupos do que pontas de cadeia. Para um sufixo novo, acrescente uma entrada à tabela; as demais tabelas de sufixos derivam dela.

### Retrato da nomenclatura

`tests/fixtures/nomenclature-snapshot.json` guarda o nome gerado para cerca de 2 000 estruturas e a releitura de cerca de 2 000 nomes. O teste `tests/nomenclature-snapshot.test.mjs` acusa qualquer diferença. Reorganizações do código não devem mudar nenhum nome. Quando uma mudança de comportamento for intencional, grave o novo retrato e confira as diferenças antes:

```sh
node scripts/nomenclature-snapshot.mjs            # compara com o retrato rápido
node scripts/nomenclature-snapshot.mjs --full     # compara com o retrato completo (~25 000 estruturas, alguns minutos)
node scripts/nomenclature-snapshot.mjs --update   # grava o comportamento atual (acrescente --full para o completo)
```

Estruturas e nomes extras do retrato ficam em `tests/fixtures/nomenclature-extra-structures.txt`, um por linha.

### Estilo do código

O código da nomenclatura é formatado com Prettier e conferido com ESLint:

```sh
npm run format    # formata
npm run lint      # aponta problemas
```

## Preparar o computador

Instale Node.js 18 ou mais recente. Depois, na pasta do projeto, execute uma vez:

```sh
npm ci
```

Isso instala a ferramenta usada somente para empacotar o app. Os visitantes do site não precisam instalar nada.

## Fazer e conferir uma alteração

Depois de editar os arquivos de `src/`, gere primeiro a versão publicável e confira em seguida:

```sh
npm run build
npm test
```

Os testes verificam partes do grafo, da nomenclatura e a presença do hash correto no CSP. O build atualiza `index.html` com o app e os três workers em linha, calcula o hash CSP e mostra o novo hash no terminal.

Inclua no commit tanto os arquivos-fonte alterados quanto o `index.html` gerado. Assim, o histórico mostra o código organizado e o site continua pronto para ser servido como um arquivo estático.

## Publicar no GitHub Pages

1. Faça o build e os testes como acima.
2. Envie para o GitHub os arquivos de código-fonte, `package.json`, `package-lock.json`, `DEVELOPMENT.md` e o `index.html` gerado.
3. No repositório, abra **Settings → Pages**. Em **Build and deployment**, escolha **Deploy from a branch**; selecione a branch usada pelo projeto e a pasta `/(root)`.
4. O arquivo `index.html` da raiz é a entrada do site. Depois de cada atualização enviada à branch escolhida, o GitHub Pages publica a nova versão.
