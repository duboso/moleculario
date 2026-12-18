# Guia de desenvolvimento

Este guia traz o que não se vê lendo um arquivo só: a organização geral, as convenções e os procedimentos. O papel e as regras de cada módulo estão no comentário no início do próprio arquivo.

## Fluxo de trabalho

É preciso o Node.js 22 ou mais recente. Na primeira vez, rode `npm ci`. Depois de cada mudança:

```sh
npm run build     # gera o index.html
npm test
npm run format    # Prettier
npm run lint      # ESLint
```

- Edite `src/` e `scripts/`, nunca o `index.html` da raiz: ele é gerado, com o app, os workers, a versão de `package.json` e o hash da CSP em linha. Não é minificado, de propósito, para continuar legível.
- Inclua no commit o código-fonte e o `index.html` gerado; um teste acusa se os dois não corresponderem.
- O GitHub Pages serve a raiz da branch `main`: cada push nela publica o site.

## Onde encontrar cada parte

| Caminho | O que contém |
| --- | --- |
| `src/index.template.html` | HTML e estilos da página |
| `src/app.js` | Interface, eventos e coordenação entre as partes |
| `src/ui/` | Cores dos elementos e desenho do visualizador 3D |
| `src/workers/` | Workers de cálculo 3D, potencial, GIF e nomenclatura |
| `src/modules/` | Química e geometria, sem interface: grafo, valência, fórmula, SMILES, simetria, potencial, vibrações |
| `src/modules/library.js` | Nomes e estruturas que a nomenclatura ainda não resolve sozinha; um teste acusa entradas que ficaram redundantes |
| `src/modules/layout2d/` | Desenho 2D a partir do grafo |
| `src/modules/geometry3d/` | Geometria 3D a partir do desenho 2D |
| `src/modules/nomenclature/` | Leitura e geração de nomes IUPAC (entrada em `nomenclature.js`) |
| `scripts/` | Build, retratos e conferência da interface |
| `tests/` | Testes e retratos (`tests/fixtures/`) |
| `assets/` | Logo, ícone e as imagens do README |

## Retratos

Um retrato guarda o resultado atual para um conjunto fixo de moléculas, e os testes acusam qualquer diferença. Uma reorganização do código não deve mudar nenhum. Numa mudança intencional, confira as diferenças antes de gravar com `--update`.

```sh
node scripts/geometry-snapshot.mjs              # layout 2D: melhoras e pioras por molécula (--summary: só os totais)
node scripts/geometry3d-snapshot.mjs            # geometria 3D
node scripts/nomenclature-snapshot.mjs          # nomenclatura (--all: lista todas as diferenças)
node scripts/nomenclature-snapshot.mjs --full   # com a bancada de 20 000 estruturas; leva alguns minutos
```

- O retrato 3D usa desenhos 2D gravados, para não depender do layout. Ele não recebe as cunhas que o editor calcula, então os centros quirais invertidos que conta podem não ocorrer no app.
- A bancada (`tests/support/nomenclature-corpus.mjs`) reúne os exemplos do Blue Book e estruturas geradas, e mede o progresso da nomenclatura. Mudá-la invalida a comparação com os retratos anteriores: só de propósito, gravando um retrato novo. Os exemplos do Blue Book são extraídos por `scripts/bluebook-examples.mjs`.
- Para acrescentar estruturas ou nomes ao retrato da nomenclatura, use `tests/fixtures/nomenclature-extra-structures.txt`, um por linha.

## Layout 2D

`layout2D` é determinístico. Cada sistema de anéis é desenhado antes, como um molde rígido; a construção parte do maior sistema, ou da cadeia principal, e cresce por camadas. No fim, o desenho é refinado e orientado.

- Todas as escolhas usam o mesmo modelo de energia (`energy.js`). Para mudar um desenho, ajuste os termos ou os pesos (`parameters.js`), sem regras por molécula.
- Os pesos seguem uma ordem de gravidade, conferida por um teste: átomos sobrepostos > cruzamento > ligação muito esticada > ângulo torto.
- Erros de leitura (cruzamento, substituinte dentro de anel, lado errado de uma dupla E/Z) decidem antes da energia.

## Geometria 3D

`build3D` parte do desenho 2D com profundidade aleatória, ou de uma geometria anterior, e satisfaz vínculos de distância por projeções sucessivas. Os pesos e ângulos ideais ficam em `parameters.js`.

- A ordem em que os vínculos são definidos importa: quando dois valem para o mesmo par de átomos, fica o último, e alguns só são definidos se o par ainda estiver livre.
- O modo rápido tem um número fixo de iterações. A relaxação para quando a energia deixa de cair; o teto de 10 s é só uma proteção.

## Nomenclatura IUPAC

Segue o Blue Book (recomendações de 2013). A cobertura, as pendências e as dúvidas estão em [IUPAC_BLUE_BOOK_AUDIT.md](IUPAC_BLUE_BOOK_AUDIT.md).

**Princípios**

- Só regras gerais, com a regra P citada no código; nada por molécula.
- Uma estrutura que exige uma regra ainda não implementada fica sem nome. Todo nome gerado é lido de volta e só é aceito se reconstruir a mesma estrutura.

**Caminho de um nome**

- O gerador percebe os grupos (`perception.js`), escolhe o grupo principal e o hidreto parental, numera, descreve os prefixos e monta uma descrição, que `render.js` escreve.
- O leitor (`parser.js`) tenta, em ordem, um leitor por operação de nomenclatura (`NAME_READERS`). Cada um devolve `undefined` se o nome não tem a sua forma, `null` se tem mas não descreve uma estrutura válida, ou a estrutura. `graph-builder.js` monta a estrutura a partir da descrição.
- Os dois lados compartilham a descrição e as tabelas: uma classe nova entra nos dois. Um sufixo novo é uma entrada em `IUPAC_SUFFIX_FORMS` (`suffixes.js`); as demais tabelas de sufixos derivam dela.

**Representações internas**

- Os prefixos são árvores (`name-tree.js`), e a grafia sai só delas.
- Um sistema fundido, com ponte ou espiro com componente policíclico é um molde de numeração fixa (`fused-rings.js`); as numerações possíveis são os isomorfismos entre o molde e a estrutura.
- Locantes especiais são guardados como números, para que as listas se comparem diretamente: `4a` é 4,05, e a ligação `1(6)` é 1,006.
- Os estereodescritores são calculados na molécula inteira, mesmo quando se nomeia um fragmento.

**Recusas e erros**

Uma recusa é `null` ou `NomenclatureError`. Todo `catch` da nomenclatura começa por `rethrowUnlessRefusal(error)`, para que um defeito no código não se passe por nome não implementado.

**Desempenho**

O nome é calculado enquanto se desenha, num worker próprio, e o custo deve crescer de forma polinomial com a estrutura:

- numa escolha entre candidatos, calcule os critérios caros só para os que ainda estão empatados;
- reaproveite a vista da molécula (`createMoleculeView`) e as descrições de substituintes já feitas.

Um teste falha se alguma das estruturas difíceis passar de 2 s.

## Interface

- **Cores:** tinta `#222`, papel branco e cinzas neutros. O verde `--accent` marca o estado ativo e `--hover`, o que está sob o mouse; o resto da cor fica com os elementos. Estilos de `:hover` vão dentro de `@media(hover:hover) and (pointer:fine)`, porque no toque o destaque ficaria preso no botão.
- **Ícones:** traço de 1,9px, exceto na barra de cima do 2D, que usa traços mais finos (1,45 a 1,8px).
- **Contraste:** texto com pelo menos 4,5:1, também sobre `--hover`. Os rótulos dos átomos são escurecidos só o necessário (`labelColor`).
- **Teclado:** todo controle é alcançável pelo Tab, com foco visível. Escape fecha o menu aberto e devolve o foco ao botão. Atalhos de uma tecla só valem com o foco no painel 2D.
- **Leitores de tela:** o nome acessível de um botão contém o seu texto visível. `#nameStatus2d` anuncia o nome da molécula quando ele muda, depois de uma pausa.
- **Preferências do sistema:** respeite movimento reduzido e alto contraste (forced colors).
- **Sem recursos externos:** a fonte, o logo e os ícones vão em linha na página. Se mudar o logo em `assets/`, atualize também as cópias em `src/index.template.html`.
- **Prévia de link:** `og:image` aponta para `assets/screenshot.png` no site publicado. Se o endereço ou o tamanho da imagem mudar, atualize as marcas `og:` em `src/index.template.html`.

Os testes do Node não cobrem canvas, DOM nem workers. Para isso, `scripts/ui-check.mjs` exercita o app num Chromium sem janela (o executável pode ser indicado em `CHROME`):

```sh
node scripts/ui-check.mjs            # resultado de cada etapa
node scripts/ui-check.mjs --hashes   # e a impressão digital dos canvases, para comparar antes e depois
```
