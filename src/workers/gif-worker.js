// Codificação de GIF animado: paleta de 256 cores por corte mediano sobre amostras dos quadros,
// pontilhado de Floyd–Steinberg e compressão LZW. Num GIF sem fundo, uma das 256 é a cor transparente. Operações, nesta ordem: `init` (tamanho e amostras), `frame` (um
// quadro, várias vezes) e `finish` (devolve o arquivo). Cada worker faz um GIF só.
import { serve } from './serve.js';

const chunks = [];
let w = 0,
  h = 0,
  length = 0;
// A cor transparente, que fica no fim da paleta, ou −1.
const TRANSPARENT = 255;
let transparentIndex = -1;
let palette = null,
  nearest = null;
function add(bytes) {
  chunks.push(bytes);
  length += bytes.length;
}
function le16(n) {
  return [n & 255, (n >>> 8) & 255];
}
function buildPalette(samples) {
  const size = transparentIndex < 0 ? 256 : TRANSPARENT,
    bins = 32768,
    counts = new Uint32Array(bins),
    red = new Float64Array(bins),
    green = new Float64Array(bins),
    blue = new Float64Array(bins);
  for (const buffer of samples) {
    const rgba = new Uint8ClampedArray(buffer);
    for (let i = 0; i < rgba.length; i += 4) {
      if (!rgba[i + 3]) continue;
      const r = rgba[i],
        g = rgba[i + 1],
        b = rgba[i + 2],
        key = ((r >> 3) << 10) | ((g >> 3) << 5) | (b >> 3);
      counts[key]++;
      red[key] += r;
      green[key] += g;
      blue[key] += b;
    }
  }
  const colors = [];
  for (let key = 0; key < bins; key++)
    if (counts[key]) {
      const count = counts[key];
      colors.push({ count, r: red[key] / count, g: green[key] / count, b: blue[key] / count });
    }
  const boxes = [colors];
  while (boxes.length < size) {
    let chosen = -1,
      chosenChannel = 'r',
      bestScore = -1;
    for (let i = 0; i < boxes.length; i++) {
      const box = boxes[i];
      if (box.length < 2) continue;
      let minR = 255,
        maxR = 0,
        minG = 255,
        maxG = 0,
        minB = 255,
        maxB = 0,
        population = 0;
      for (const c of box) {
        minR = Math.min(minR, c.r);
        maxR = Math.max(maxR, c.r);
        minG = Math.min(minG, c.g);
        maxG = Math.max(maxG, c.g);
        minB = Math.min(minB, c.b);
        maxB = Math.max(maxB, c.b);
        population += c.count;
      }
      const ranges = [maxR - minR, maxG - minG, maxB - minB],
        channel = ranges.indexOf(Math.max(...ranges)),
        range = ranges[channel],
        score = range * Math.sqrt(population);
      if (score > bestScore) {
        bestScore = score;
        chosen = i;
        chosenChannel = ['r', 'g', 'b'][channel];
      }
    }
    if (chosen < 0) break;
    const box = boxes[chosen].slice().sort((a, b) => a[chosenChannel] - b[chosenChannel]);
    let total = 0;
    for (const c of box) total += c.count;
    // Se a última cor sozinha passa da metade, como um fundo claro, é ela que se separa das outras.
    let accumulated = 0,
      split = box.length - 1;
    for (let i = 0; i < box.length - 1; i++) {
      accumulated += box[i].count;
      if (accumulated >= total / 2) {
        split = i + 1;
        break;
      }
    }
    boxes.splice(chosen, 1, box.slice(0, split), box.slice(split));
  }
  palette = new Uint8Array(768);
  for (let i = 0; i < size; i++) {
    const box = boxes[Math.min(i, boxes.length - 1)];
    let count = 0,
      r = 0,
      g = 0,
      b = 0;
    for (const c of box) {
      count += c.count;
      r += c.r * c.count;
      g += c.g * c.count;
      b += c.b * c.count;
    }
    palette[i * 3] = Math.round(r / count);
    palette[i * 3 + 1] = Math.round(g / count);
    palette[i * 3 + 2] = Math.round(b / count);
  }
  nearest = new Uint8Array(bins);
  for (let key = 0; key < bins; key++) {
    const r = ((key >> 10) & 31) * 8 + 4,
      g = ((key >> 5) & 31) * 8 + 4,
      b = (key & 31) * 8 + 4;
    let best = Infinity,
      index = 0;
    for (let i = 0; i < size; i++) {
      const dr = r - palette[i * 3],
        dg = g - palette[i * 3 + 1],
        db = b - palette[i * 3 + 2],
        distance = dr * dr * 0.299 + dg * dg * 0.587 + db * db * 0.114;
      if (distance < best) {
        best = distance;
        index = i;
      }
    }
    nearest[key] = index;
  }
}
function init(width, height, samples, transparent) {
  w = width;
  h = height;
  transparentIndex = transparent ? TRANSPARENT : -1;
  buildPalette(samples);
  add(new Uint8Array([71, 73, 70, 56, 57, 97, ...le16(w), ...le16(h), 247, 0, 0]));
  add(palette);
  add(new Uint8Array([33, 255, 11, 78, 69, 84, 83, 67, 65, 80, 69, 50, 46, 48, 3, 1, 0, 0, 0]));
}
function quantize(rgba) {
  const pixels = new Uint8Array(rgba.length / 4),
    curR = new Float32Array(w + 2),
    curG = new Float32Array(w + 2),
    curB = new Float32Array(w + 2),
    nextR = new Float32Array(w + 2),
    nextG = new Float32Array(w + 2),
    nextB = new Float32Array(w + 2);
  for (let y = 0; y < h; y++) {
    for (let x = 0; x < w; x++) {
      const p = (y * w + x) * 4,
        e = x + 1;
      if (!rgba[p + 3]) {
        pixels[y * w + x] = TRANSPARENT;
        continue;
      }
      const r = Math.max(0, Math.min(255, Math.round(rgba[p] + curR[e]))),
        g = Math.max(0, Math.min(255, Math.round(rgba[p + 1] + curG[e]))),
        b = Math.max(0, Math.min(255, Math.round(rgba[p + 2] + curB[e])));
      const index = nearest[((r >> 3) << 10) | ((g >> 3) << 5) | (b >> 3)],
        q = index * 3;
      pixels[y * w + x] = index;
      const er = r - palette[q],
        eg = g - palette[q + 1],
        eb = b - palette[q + 2];
      curR[e + 1] += (er * 7) / 16;
      nextR[e - 1] += (er * 3) / 16;
      nextR[e] += (er * 5) / 16;
      nextR[e + 1] += er / 16;
      curG[e + 1] += (eg * 7) / 16;
      nextG[e - 1] += (eg * 3) / 16;
      nextG[e] += (eg * 5) / 16;
      nextG[e + 1] += eg / 16;
      curB[e + 1] += (eb * 7) / 16;
      nextB[e - 1] += (eb * 3) / 16;
      nextB[e] += (eb * 5) / 16;
      nextB[e + 1] += eb / 16;
    }
    curR.set(nextR);
    curG.set(nextG);
    curB.set(nextB);
    nextR.fill(0);
    nextG.fill(0);
    nextB.fill(0);
  }
  return pixels;
}
/* O dicionário do LZW: o código de cada sequência já vista (código do começo × 256 + cor seguinte), ou 0. */
const dict = new Uint16Array(4096 * 256);
function lzw(pixels) {
  const clear = 256,
    end = 257,
    out = [];
  let codeSize = 9,
    nextCode = 258,
    bitBuffer = 0,
    bitCount = 0;
  const emit = code => {
    bitBuffer |= code << bitCount;
    bitCount += codeSize;
    while (bitCount >= 8) {
      out.push(bitBuffer & 255);
      bitBuffer >>>= 8;
      bitCount -= 8;
    }
  };
  dict.fill(0);
  emit(clear);
  if (!pixels.length) {
    emit(end);
    if (bitCount) out.push(bitBuffer & 255);
    return new Uint8Array(out);
  }
  let prefix = pixels[0];
  for (let i = 1; i < pixels.length; i++) {
    const symbol = pixels[i],
      key = prefix * 256 + symbol,
      found = dict[key];
    if (found) {
      prefix = found;
      continue;
    }
    emit(prefix);
    if (nextCode < 4096) {
      dict[key] = nextCode++;
      if (nextCode > 1 << codeSize && codeSize < 12) codeSize++;
    } else {
      emit(clear);
      dict.fill(0);
      nextCode = 258;
      codeSize = 9;
    }
    prefix = symbol;
  }
  emit(prefix);
  emit(end);
  if (bitCount) out.push(bitBuffer & 255);
  return new Uint8Array(out);
}
function frame(rgba, delay) {
  // Sem fundo, cada quadro é apagado antes do seguinte (descarte 2), que senão se somaria a ele.
  const [flags, index] = transparentIndex < 0 ? [0, 0] : [(2 << 2) | 1, transparentIndex];
  add(new Uint8Array([33, 249, 4, flags, delay, 0, index, 0, 44, 0, 0, 0, 0, ...le16(w), ...le16(h), 0, 8]));
  const data = lzw(quantize(new Uint8ClampedArray(rgba)));
  for (let i = 0; i < data.length; i += 255) {
    const count = Math.min(255, data.length - i),
      block = new Uint8Array(count + 1);
    block[0] = count;
    block.set(data.subarray(i, i + count), 1);
    add(block);
  }
  add(new Uint8Array([0]));
}
function finish() {
  add(new Uint8Array([59]));
  const file = new Uint8Array(length);
  let offset = 0;
  for (const chunk of chunks) {
    file.set(chunk, offset);
    offset += chunk.length;
  }
  return file.buffer;
}

serve(
  {
    init: ({ width, height, samples, transparent }) => init(width, height, samples, transparent),
    frame: ({ pixels, delay }) => frame(pixels, delay),
    finish(_, { transfer }) {
      const file = finish();
      transfer([file]);
      return file;
    }
  },
  { failureMessage: 'Falha ao codificar o GIF.' }
);
