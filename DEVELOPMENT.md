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
| `src/modules/nomenclature.js` | Leitura e geração de nomes |
| `src/modules/geometry.js`, `math3d.js`, `vibrations.js` | Geometria 2D/3D e vibrações |
| `src/modules/potential.js`, `smiles.js`, `constants.js` | Potencial eletrostático, SMILES e valores comuns |
| `src/workers/` | Código dos workers de cálculo, potencial e GIF |
| `src/index.template.html` | HTML e estilos usados como base para gerar a página |
| `scripts/build.mjs` | Junta a aplicação e os workers no HTML e recalcula o hash CSP |
| `tests/` | Verificações das rotinas extraídas e do HTML gerado |
| `index.html` | Arquivo final que o GitHub Pages publica |

Edite os arquivos de `src/` e `scripts/`, não o JavaScript embutido em `index.html`. O HTML da raiz é recriado durante o build.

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
