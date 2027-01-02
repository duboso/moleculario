# Changelog

## 0.14.6

### Nomes

- Mais nomes na forma preferida da IUPAC e mais classes com nome:
  - duplas seguidas e duplas localizadas em anéis, pelas convenções δ e Δ: `2λ⁴δ²-tieno[3,4-c]tiofeno`, `1,6-dimetil-Δ¹-heptaleno`;
  - anéis fundidos, com pontes, espiros e ciclofanos que antes saíam com nomes de policiclos (`pentaciclo[…]`) ou ficavam sem nome;
  - átomos com λ em cadeias;
  - ácidos difosfônicos e outros ácidos com vários centros: `ácido 1-benzil-3-etildifosfônico`;
  - fosforotioatos, tioperoxoatos, ácidos azonosos e azínicos, e ânions de amidas desenhados com a carga no O (`…carboximidato`).
- Dissulfetos de acila têm nome de éster: `etano(ditioperoxoato) de metila`, antes `1-(metildissulfanil)etan-1-ona`.
- Os tri-haletos de nitrogênio têm o nome sistemático do Blue Book, com o de uso como nome comum: `amida dicloro-hipoclorosa` (tricloreto de nitrogênio).
- Alguns nomes dependiam da ordem em que os átomos foram desenhados ou davam o número menor ao grupo errado: `N⁴-hidroxi-N¹-metilbutanodiamida` agora é `N¹-hidroxi-N⁴-metilbutanodiamida`.
- R, S, E, Z e os locantes com letras sobrescritas aparecem em itálico em mais nomes.

### Editor

- O `R` de um SMILES copiado do app volta como R ao ser colado na busca. Antes, aparecia como um asterisco.
- A dorzolamida entrou na busca.

### Textos

- README com a imagem de um nome sistemático longo e outros exemplos de nomes.
- "Sobre o app" com as fontes da convenção δ e da regra que diz quando as duplas de um anel ficam localizadas.

## 0.14.5

### Visualizador 3D

- Novo estilo "Elétrons como ondas": uma nuvem mostra a densidade dos elétrons das ligações, inteira, com a parte π colorida ou com σ e π separados. Com os pares livres desligados, eles entram na nuvem.
- A deslocalização de elétrons agora parece uma ligação dupla com o segundo bastão tracejado, no lugar da nuvem cinza.
- O H de um OH ou NH aponta para um par livre próximo, como no salicilaldeído, no catecol e no glicerol. Ao lado dele num anel, um grupo como o CHO ou o COOH gira para formar a ligação de hidrogênio.
- Um grupo plano que encostava no vizinho do anel, como o CHO ao lado de um Cl, fica do outro lado. Nos dois casos, o 3D pode aparecer girado em relação ao desenho.
- O H das oximas fica do lado certo.
- Os pares livres ficaram maiores no estilo "Esferas (CPK)".

### Editor

- Grupos R (R, R¹ a R⁹), para representar substituintes quaisquer: na janela dos elementos ou com a tecla R. No SMILES, o R¹ é `[*:1]`.

### Textos

- "Sobre o app" com as fontes da nuvem de elétrons, a licença do YAeHMOP e o PubChem, usado para testar os nomes.

## 0.14.4

### Nomes

- Mais compostos recebem nome:
  - carbonila ligada ao N de um anel e sulfonas cíclicas como grupo: `ácido 4-(piperidina-1-carbonil)benzoico`;
  - hidrazidas, hidrazonas, oximas e amidoximas em mais posições, também com E ou Z: `4-[(1Z)-N-hidroxietanimidoil]fenol`;
  - sulfonatos de oximas, ácidos hidroxâmicos, azidas de acila, amidinas e guanidinas ao lado de outro grupo;
  - vários carbamatos ou carbonatos na mesma molécula;
  - ácidos com S, Se ou Te no lugar do O, peroxiácidos como o `ácido etanoperoxotioico` e grupos sulfonimidoíla;
  - mais íons com várias cargas e cadeias de heteroátomos com carga.
- Compostos de metais desenhados com ligações, como TiCl₄ e FeCl₃, têm o mesmo nome do sal: `cloreto de titânio(4+)`.
- Alguns nomes com indaceno saíam com um "s" fora do lugar: `2-metils-indaceno` agora é `2-metil-s-indaceno`.

### Visualizador 3D

- A porfina e outros anéis grandes aromáticos são planos. O coranuleno e o sumaneno formam uma cuia.
- Ângulos e comprimentos das ligações do Se, As, Te e Sb com par livre seguem os medidos ou calculados: no H₂Se, 90,9° em vez de 109,5°.
- Comprimentos corrigidos em ligações de halogênios com B, Al, Be, Mg, Ti, Si, P, As e O, como as do BBr₃ e do TiCl₄.

### Editor

- Anéis pequenos dentro de um anel grande saem regulares e sem cruzamentos, como no calix[4]areno, na `α-ciclodextrina` e nas porfirinas sem metal.

### Textos

- "Sobre o app" com as fontes das medidas novas.

## 0.14.3

### Nomes

- Mais nomes na forma preferida da IUPAC:
  - sem os locantes que não são necessários: `dimetilformamida`, `octafluoropropanimidamida`, `ácido (S)-amino(fenil)acético`;
  - com as partes iguais multiplicadas: `1,1′-[1,4-fenilenobis(oxi)]dibenzeno`, `ácido 4,4′-butanodioildibenzoico`;
  - ésteres de um poliol com o mesmo ácido: `diacetato de (2R)-propano-1,2-di-ila`;
  - anéis fundidos grandes: o dibenzo-18-coroa-6 e o `benzo[1,2:4,5]di[7]anuleno`.
- Algumas amidas e aminas com duas partes equivalentes mudaram de nome, como `N-(2-amino-2-oxoetil)acetamida`.
- Classes novas: compostos aci-nitro (`ácido etilidenoazínico`), derivados do ácido ciânico (`cloreto carbononitrídico`, o cloreto de cianogênio), tionitritos e anidridos com o ácido nítrico, o nitroso e o ciânico.
- Os íons de anel, como o imidazólio, têm um só nome, qualquer que seja a forma de ressonância desenhada.
- NO, NO₂ e ClO₂ têm o mesmo nome em todas as formas desenhadas. O ClO₂ entrou na busca.
- O E/Z de um anel de oito átomos ou mais é citado também quando o anel é um substituinte.
- O nome do taxol e o de outras moléculas com R, S, E ou Z nos prefixos se dividem em trechos que acendem os seus átomos.
- Ésteres de fósforo com cianato, como o CH₃P(=O)(OCH₃)OCN, recebiam um nome errado e agora ficam sem nome.

### Visualizador 3D

- O NO₂ e os radicais acila e vinila são angulares, e o anel do radical fenila é regular.
- O elétron sozinho de um radical aparece no 3D, também com os pares livres desligados.
- A deslocalização de elétrons aparece também no CO₂, no SO₂, no SO₃ e em moléculas parecidas, no 2D e no 3D.
- A nuvem chega até o cloro ligado a um anel ou a uma dupla, com o contorno mais liso. No bromo e no iodo, ela para antes, como nos cálculos quânticos.
- A nuvem é calculada sem travar a página. Se demora, aparece o aviso "Calculando a nuvem…".
- O mapa de potencial está em kJ·mol⁻¹·e⁻¹, com a escala padrão de ±160. Na imagem exportada, a legenda cresce com o tamanho dela.

### Editor

- O SO₂ e o NO₂ são desenhados em ângulo.

### Textos

- O README mostra a nuvem do clorobenzeno e diz em porcentagem o erro do mapa de potencial.

## 0.14.2

### Visualizador 3D

- As gotas dos pares de elétrons livres aparecem também nos celulares em que sumiam ou se reduziam a um pequeno disco.

## 0.14.1

### Visualizador 3D

- A deslocalização de elétrons aparece como uma nuvem cinza, no lugar da linha tracejada, que continua no 2D. A forma vem da densidade π aproximada, pelo método de Hückel. Em volta de átomos sem um plano, como o S do sulfato, a nuvem é um esquema. Uma nota no rodapé diz qual dos dois aparece e lembra que a nuvem não é um orbital.
- Quando o app testa outras formas para a molécula, o aviso mostra a contagem: "Procurando uma forma melhor… (3 de 8)".

### Nomes

- Alguns sais e ânions passaram à forma preferida da IUPAC: `metóxido de sódio`, `etóxido de sódio`, `terc-butóxido de potássio`, `fenóxido de sódio`. As formas antigas, como `metanolato`, continuam sendo lidas.
- `ácido oxâmico`, `oxamato`, `brometo de oxamoíla` e `oxalonitrila`.
- `ácido isotiociânico` (HNCS).
- Grupos citados como prefixo: `ácido 3-(metilnitramido)propanoico`, `ácido 3-(etano-hidrazonamido)propanoico`.
- Difosfatos com só parte dos hidrogênios trocados, como o `hidrogenodifosfato de sódio e 1,3-dimetila`, recebem nome.
- Carbamatos de oximas, como o aldicarbe e o metomil, recebem nome.

### Editor

- A grade hexagonal fica parada quando um átomo é movido. Antes, podia girar junto com ele.

### Textos

- O README tem imagens da configuração E/Z, da perspectiva e da deslocalização de elétrons.
- O "Sobre o moleculário" explica por que alguns nomes podem ser diferentes do esperado e tem um link para avisar de um erro.
