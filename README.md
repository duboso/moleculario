# Moleculário

Editor de moléculas simples, executado no navegador.

## Recursos

- Desenho e edição de estruturas moleculares em 2D.
- Leitura de um subconjunto de SMILES e geração parcial de nomes IUPAC.
- Visualização 3D, refinamento de geometria e animações vibracionais qualitativas.
- Mapas aproximados de potencial eletrostático e vetores de dipolo.
- Exportação de imagens 2D e 3D e de animações GIF.
- Visualização das moléculas 3D com anaglifos vermelho/ciano.

## Como usar

Abra `index.html` em um navegador moderno com JavaScript habilitado. O app é autocontido e não requer instalação de dependências.

## Privacidade

O projeto não coleta, armazena nem envia dados do usuário ou estruturas moleculares para servidores externos. Todo o processamento ocorre localmente no navegador.

## Limitações

A leitura de SMILES e a conversão de nomes IUPAC são parciais. A geometria 3D, as cargas e o potencial eletrostático são aproximações locais. As animações vibracionais são qualitativas e não calculam frequências espectroscópicas. Os resultados não substituem ferramentas de química computacional validadas.

Os limites conhecidos do algoritmo de nomenclatura estão descritos em [IUPAC_BLUE_BOOK_AUDIT.md](IUPAC_BLUE_BOOK_AUDIT.md).

## Créditos

Consulte a seção **Créditos e referências** no app para fontes, métodos e avisos de terceiros.

## Licença

O código próprio do projeto está sob a licença BSD 3-Clause. Consulte `LICENSE`.
