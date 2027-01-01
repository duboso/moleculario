// O desenho do visualizador 3D pela placa de vídeo (WebGL 2), num canvas próprio, que depois é copiado para o da tela. A cena
// e a vista são as mesmas do desenho pelo processador (render.js), que fica no lugar deste enquanto ele se prepara, se a
// placa falhar ou se não houver uma.
import { sectorsOnTop } from '../bond-angles.js';
import { potentialColors, potentialRange } from '../potential-surface.js';
import { planeLook, projectedPlanes } from '../symmetry-planes.js';
import { backgroundOf } from '../view.js';
import { createPace } from './pace.js';
import { LOBE_VERTICES, PROGRAMS } from './shaders.js';

const CONTEXT = {
    alpha: false,
    antialias: false,
    depth: false,
    stencil: false,
    failIfMajorPerformanceCaveat: true
  },
  // Placas simuladas pelo processador, mais lentas que o desenho por ele.
  SOFTWARE = /swiftshader|llvmpipe|softpipe|software|basic render/i,
  // De quanto em quanto tempo ver se os programas ficaram prontos e quanto esperar onde o navegador não sabe dizer, em ms.
  POLL = 30,
  BLIND_WAIT = 500;

function isSoftware(gl) {
  const name = String(gl.getParameter(gl.RENDERER)),
    // O Chromium e o Safari só dizem o nome da placa por esta extensão; no Firefox, ela já não é usada.
    details = /webkit/i.test(name) && gl.getExtension('WEBGL_debug_renderer_info');
  return SOFTWARE.test(details ? gl.getParameter(details.UNMASKED_RENDERER_WEBGL) : name);
}

/* Começa a compilar os programas, todos ao mesmo tempo. */
const startPrograms = gl =>
  Object.entries(PROGRAMS).map(([name, { attributes, vertex, fragment }]) => {
    const program = gl.createProgram();
    for (const [type, source] of [
      [gl.VERTEX_SHADER, vertex],
      [gl.FRAGMENT_SHADER, fragment]
    ]) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      gl.attachShader(program, shader);
      gl.deleteShader(shader);
    }
    gl.linkProgram(program);
    return { name, program, attributes };
  });

/* Um programa compilado: os seus valores, por nome, e a memória das instâncias que ele desenha. */
function finishProgram(gl, { name, program, attributes }) {
  if (!gl.getProgramParameter(program, gl.LINK_STATUS))
    throw new Error(`${name}: ${gl.getProgramInfoLog(program)}`);
  const setters = {
      [gl.FLOAT]: (at, x) => gl.uniform1f(at, x),
      [gl.FLOAT_VEC2]: (at, x) => gl.uniform2fv(at, x),
      [gl.FLOAT_VEC3]: (at, x) => gl.uniform3fv(at, x),
      [gl.FLOAT_VEC4]: (at, x) => gl.uniform4fv(at, x),
      [gl.FLOAT_MAT3]: (at, x) => gl.uniformMatrix3fv(at, false, x),
      [gl.FLOAT_MAT4]: (at, x) => gl.uniformMatrix4fv(at, false, x),
      [gl.SAMPLER_2D]: (at, x) => gl.uniform1i(at, x)
    },
    uniforms = {};
  for (let k = 0; k < gl.getProgramParameter(program, gl.ACTIVE_UNIFORMS); k++) {
    const { name: uniform, type } = gl.getActiveUniform(program, k),
      at = gl.getUniformLocation(program, uniform);
    // Uma lista vem com o nome do primeiro item, `colors[0]`.
    uniforms[uniform.replace('[0]', '')] = value => setters[type](at, value);
  }
  const array = gl.createVertexArray(),
    buffer = gl.createBuffer(),
    size = Object.values(attributes).reduce((sum, count) => sum + count, 0);
  let offset = 0;
  gl.bindVertexArray(array);
  gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
  for (const [attribute, count] of Object.entries(attributes)) {
    const at = gl.getAttribLocation(program, attribute);
    gl.enableVertexAttribArray(at);
    gl.vertexAttribPointer(at, count, gl.FLOAT, false, size * 4, offset * 4);
    gl.vertexAttribDivisor(at, 1);
    offset += count;
  }
  gl.bindVertexArray(null);
  return { program, uniforms, array, buffer, size };
}

/* O que os programas precisam saber de uma vista, num canvas de width × height desenhado com `samples` amostras por pixel. */
function viewUniforms({ cx, cy, sc, eyeX, Dc }, { width, height, dpr }, columns, rows) {
  const across = (2 * dpr) / width,
    up = (2 * dpr) / height,
    left = across * (cx + eyeX * sc) - 1,
    top = 1 - up * cy,
    // Quanto mede uma amostra e a altura do canvas, em px da página.
    stepX = width / (columns * dpr),
    stepY = height / (rows * dpr),
    tall = height / dpr;
  return {
    eye: [eyeX, 0, Dc],
    scale: sc,
    pixel: [across, up],
    // O z-buffer vai de Dc/2 a 3·Dc/2 do olho; a molécula ocupa a metade do meio.
    projection: [
      ...[across * sc * Dc, 0, 0, 0],
      ...[0, up * sc * Dc, 0, 0],
      ...[-left, -top, -2, -1],
      ...[left * Dc - across * sc * Dc * eyeX, top * Dc, Dc / 2, Dc]
    ],
    depths: [1.5, -0.75 * Dc],
    rays: [stepX / sc, stepY / sc, -cx / sc - eyeX, (cy - tall) / sc],
    toPage: [stepX, -stepY, 0, tall]
  };
}

/* `onChange` é chamada quando o desenho passa a ser, ou deixa de ser, possível pela placa. `testing`: aceita uma placa
   simulada, por mais lenta que seja. */
export function createGpuRenderer({ onChange, testing = false }) {
  const canvas = document.createElement('canvas');
  // 'idle', 'preparing', 'ready', 'lost' (o navegador tomou a placa, e pode devolvê-la) ou 'off'.
  let state = 'idle',
    gl = null,
    programs = null,
    pace = null,
    scene = null,
    layers = null,
    front = null,
    meshes = {};

  function setState(next) {
    if (state === next) return;
    const usable = state === 'ready';
    state = next;
    if (usable !== (state === 'ready')) onChange();
  }
  /* Desiste da placa até a página ser recarregada. */
  function turnOff() {
    setState('off');
    gl?.getExtension('WEBGL_lose_context')?.loseContext();
    gl = programs = scene = layers = front = null;
    meshes = {};
    canvas.width = canvas.height = 1;
  }
  function prepare() {
    if (state !== 'idle') return;
    state = 'preparing';
    canvas.addEventListener('webglcontextlost', event => {
      if (state === 'off') return;
      event.preventDefault();
      setState('lost');
    });
    canvas.addEventListener('webglcontextrestored', build);
    gl = canvas.getContext('webgl2', { ...CONTEXT, failIfMajorPerformanceCaveat: !testing });
    if (!gl || (!testing && isSoftware(gl))) turnOff();
    else build();
  }
  /* Compila os programas sem prender a página: só pergunta por eles quando devem estar prontos. */
  function build() {
    if (state === 'off') return;
    state = 'preparing';
    scene = layers = front = null;
    meshes = {};
    const started = startPrograms(gl),
      parallel = gl.getExtension('KHR_parallel_shader_compile'),
      isDone = ({ program }) => gl.getProgramParameter(program, parallel.COMPLETION_STATUS_KHR);
    gl.flush();
    const finish = () => {
      if (state !== 'preparing' || gl.isContextLost()) return;
      if (parallel && !started.every(isDone)) {
        setTimeout(finish, POLL);
        return;
      }
      try {
        programs = Object.fromEntries(started.map(entry => [entry.name, finishProgram(gl, entry)]));
        pace = createPace(gl, { steady: testing });
      } catch (error) {
        console.warn('Desenho 3D pela placa de vídeo indisponível.', error);
        turnOff();
        return;
      }
      setState('ready');
    };
    setTimeout(finish, parallel ? POLL : BLIND_WAIT);
  }

  /* Uma imagem fora da tela, com o z-buffer `depth`. */
  function createImage(format, columns, rows, depth) {
    const texture = gl.createTexture(),
      framebuffer = gl.createFramebuffer();
    gl.bindTexture(gl.TEXTURE_2D, texture);
    gl.texStorage2D(gl.TEXTURE_2D, 1, format, columns, rows);
    for (const [key, value] of [
      [gl.TEXTURE_MIN_FILTER, gl.LINEAR],
      [gl.TEXTURE_MAG_FILTER, gl.LINEAR],
      [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE],
      [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]
    ])
      gl.texParameteri(gl.TEXTURE_2D, key, value);
    gl.bindFramebuffer(gl.FRAMEBUFFER, framebuffer);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, texture, 0);
    gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.RENDERBUFFER, depth);
    if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE)
      throw new Error('A placa de vídeo recusou a imagem.');
    return { texture, framebuffer, columns, rows, depth };
  }
  function releaseImage(image) {
    if (!image) return;
    gl.deleteFramebuffer(image.framebuffer);
    gl.deleteTexture(image.texture);
  }
  /* Só a profundidade, sem cor, para ser lida por outro programa. */
  function createDepthImage(columns, rows) {
    const texture = gl.createTexture(),
      framebuffer = gl.createFramebuffer();
    gl.bindTexture(gl.TEXTURE_2D, texture);
    gl.texStorage2D(gl.TEXTURE_2D, 1, gl.DEPTH_COMPONENT24, columns, rows);
    for (const key of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER])
      gl.texParameteri(gl.TEXTURE_2D, key, gl.NEAREST);
    for (const key of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T])
      gl.texParameteri(gl.TEXTURE_2D, key, gl.CLAMP_TO_EDGE);
    gl.bindFramebuffer(gl.FRAMEBUFFER, framebuffer);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.TEXTURE_2D, texture, 0);
    if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE)
      throw new Error('A placa de vídeo recusou a imagem.');
    return { texture, framebuffer, columns, rows };
  }
  /* A imagem da cena, no tamanho pedido. A das camadas dos planos só existe se eles aparecerem; a da profundidade da nuvem, se ela
     aparecer junto de gotas. */
  function prepareImages(columns, rows, withLayers, withFront) {
    if (scene?.columns !== columns || scene?.rows !== rows) {
      if (scene) gl.deleteRenderbuffer(scene.depth);
      releaseImage(scene);
      releaseImage(layers);
      releaseImage(front);
      layers = front = null;
      const depth = gl.createRenderbuffer();
      gl.bindRenderbuffer(gl.RENDERBUFFER, depth);
      gl.renderbufferStorage(gl.RENDERBUFFER, gl.DEPTH_COMPONENT24, columns, rows);
      scene = createImage(gl.RGBA8, columns, rows, depth);
    }
    if (withLayers) layers ??= createImage(gl.RG8, columns, rows, scene.depth);
    if (withFront) front ??= createDepthImage(columns, rows);
  }

  function use(name, ...values) {
    const { program, array, uniforms } = programs[name];
    gl.useProgram(program);
    gl.bindVertexArray(array);
    for (const [key, value] of values.flatMap(group => Object.entries(group))) uniforms[key]?.(value);
  }
  /* Guarda na placa as instâncias de um programa: uma lista de números por instância. Devolve quantas são. */
  function store(name, instances) {
    if (!instances.length) return 0;
    gl.bindBuffer(gl.ARRAY_BUFFER, programs[name].buffer);
    gl.bufferData(gl.ARRAY_BUFFER, Float32Array.from(instances.flat()), gl.STREAM_DRAW);
    return instances.length;
  }
  const drawInstances = count => gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, count),
    drawScreen = () => gl.drawArrays(gl.TRIANGLES, 0, 3);
  function bindImage(image) {
    gl.bindFramebuffer(gl.FRAMEBUFFER, image.framebuffer);
    gl.viewport(0, 0, image.columns, image.rows);
  }

  /* As malhas (a do potencial e as da nuvem, cada uma com o seu nome em `key`) ficam na placa; durante o giro, só a rotação muda. De
     uma malha nova, só vai para lá a lista que não é a mesma: numa vibração, as posições. */
  function storeMesh(name, source, place = name) {
    const mesh = (meshes[place] ??= { array: gl.createVertexArray(), stored: {} }),
      { program } = programs[name];
    gl.bindVertexArray(mesh.array);
    const load = (kind, key) => {
      const data = source[key],
        kept = (mesh.stored[key] ??= { buffer: gl.createBuffer() });
      if (kept.data === data) return false;
      kept.data = data;
      gl.bindBuffer(kind, kept.buffer);
      gl.bufferData(kind, data, gl.DYNAMIC_DRAW);
      return true;
    };
    for (const [attribute, key, count] of [
      ['position', 'positions', 3],
      ['normal', 'normals', 3],
      ['potential', 'potentials', 1],
      ['share', 'shares', 1],
      ['free', 'free', 1]
    ]) {
      if (!source[key] || !load(gl.ARRAY_BUFFER, key)) continue;
      const at = gl.getAttribLocation(program, attribute);
      gl.enableVertexAttribArray(at);
      gl.vertexAttribPointer(at, count, gl.FLOAT, false, 0, 0);
    }
    load(gl.ELEMENT_ARRAY_BUFFER, 'indices');
    gl.bindVertexArray(null);
    mesh.count = source.indices.length;
  }
  /* Desenha a malha com o programa dela, já preparado, só com os triângulos voltados para o olho. */
  function drawMesh(place) {
    gl.bindVertexArray(meshes[place].array);
    gl.enable(gl.CULL_FACE);
    gl.drawElements(gl.TRIANGLES, meshes[place].count, gl.UNSIGNED_INT, 0);
    gl.disable(gl.CULL_FACE);
  }

  /* Desenha a cena (describeScene, em render.js) no alvo, em cada vista: uma ou, no anáglifo, a do olho esquerdo, no
     vermelho, e a do direito, no verde e no azul. `exporting`: é uma imagem para salvar, sempre na melhor resolução. Devolve
     falso se a placa não pode desenhá-la. */
  function draw(V, content, views, { canvas: target, context, dpr }, exporting) {
    // O navegador pode ter tomado a placa sem ter avisado ainda; copiar o canvas dela apagaria a imagem.
    if (state !== 'ready' || gl.isContextLost()) return false;
    const { width, height } = target,
      size = { width, height, dpr: dpr || 1 },
      samples = exporting ? pace.exportScale(width, height) : pace.scaleFor(width, height, size.dpr);
    if (!samples) {
      turnOff();
      return false;
    }
    if (!exporting) pace.begin();
    const started = performance.now(),
      columns = Math.max(1, Math.round(width * samples)),
      rows = Math.max(1, Math.round(height * samples)),
      { cylinders, spheres, lobes, sectors, planes } = content;
    if (canvas.width !== width) canvas.width = width;
    if (canvas.height !== height) canvas.height = height;
    try {
      prepareImages(columns, rows, planes, Boolean(content.cloud) && lobes.length > 0);
    } catch (error) {
      console.warn(error.message);
      turnOff();
      return false;
    }
    const counts = {
      cylinder: store(
        'cylinder',
        cylinders.map(({ a, b, r, ca, cb }) => [a.x, a.y, a.z, r, b.x, b.y, b.z, ...ca, ...cb])
      ),
      sphere: store(
        'sphere',
        spheres.map(({ p, r, color, specular }) => [p.x, p.y, p.z, r, ...color, specular])
      ),
      lobe: store(
        'lobe',
        lobes.map(({ x, y, z, axis, width, scale }) => [x, y, z, width, ...axis, scale])
      ),
      sector: store(
        'sector',
        sectors.map(({ center, radius, u, w, theta, color }) =>
          [center, radius, u, Math.cos(theta), w, Math.sin(theta), color].flat()
        )
      )
    };
    if (content.mesh) storeMesh('surface', content.mesh);
    const cloud = content.cloud?.meshes.map((mesh, k) => 'cloud' + k) ?? [];
    content.cloud?.meshes.forEach((mesh, k) => storeMesh('cloud', mesh, cloud[k]));

    bindImage(scene);
    gl.disable(gl.BLEND);
    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LESS);
    gl.colorMask(true, true, true, true);
    gl.clearColor(...backgroundOf(V).map(x => x / 255), 1);
    gl.clear(gl.COLOR_BUFFER_BIT);
    views.forEach((view, eye) => {
      const uniforms = {
          ...viewUniforms(view, size, columns, rows),
          haze: [...backgroundOf(V).map(x => x / 255), 1 / view.radius]
        },
        both = views.length === 1,
        turn = [0, 1, 2].flatMap(k => V.R.map(row => row[k])),
        paintEye = () => gl.colorMask(both || eye === 0, both || eye === 1, both || eye === 1, true);
      paintEye();
      gl.disable(gl.BLEND);
      gl.enable(gl.DEPTH_TEST);
      gl.depthMask(true);
      gl.clear(gl.DEPTH_BUFFER_BIT);
      if (content.mesh) {
        use('surface', uniforms, {
          turn,
          range: potentialRange(V),
          colors: potentialColors(V).flat()
        });
        drawMesh('surface');
      }
      const drawSolids = () => {
        for (const name of ['cylinder', 'sphere'])
          if (counts[name]) {
            use(name, uniforms);
            drawInstances(counts[name]);
          }
      };
      drawSolids();
      if (counts.lobe && cloud.length) {
        bindImage(front);
        gl.clear(gl.DEPTH_BUFFER_BIT);
        use('cloud', uniforms, { turn });
        for (const place of cloud) drawMesh(place);
        bindImage(scene);
      }
      // Os translúcidos, por cima: comparados com o z-buffer, sem mudá-lo.
      gl.depthMask(false);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      const drawLobes = layer => {
        if (!counts.lobe) return;
        // Sem a nuvem, nenhuma textura: a da imagem que está sendo pintada não pode ficar ligada ao programa.
        gl.bindTexture(gl.TEXTURE_2D, layer ? front.texture : null);
        // Só os triângulos voltados para o olho: a gota é convexa, e cada amostra é pintada uma vez.
        use('lobe', uniforms, { front: 0, layer });
        gl.enable(gl.CULL_FACE);
        gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, LOBE_VERTICES, counts.lobe);
        gl.disable(gl.CULL_FACE);
      };
      drawLobes(cloud.length ? 1 : 0);
      if (cloud.length) {
        const { tint, piTint, opacity } = content.cloud;
        // De cada malha, só a camada da frente: primeiro a profundidade dela, depois a cor.
        use('cloud', uniforms, { turn, tint, piTint, opacity });
        for (const place of cloud) {
          gl.colorMask(false, false, false, false);
          gl.depthMask(true);
          gl.depthFunc(gl.LESS);
          drawMesh(place);
          paintEye();
          gl.depthMask(false);
          gl.depthFunc(gl.EQUAL);
          drawMesh(place);
        }
        // O que vem depois só é escondido pelos sólidos.
        gl.colorMask(false, false, false, false);
        gl.depthMask(true);
        gl.depthFunc(gl.LESS);
        gl.clear(gl.DEPTH_BUFFER_BIT);
        drawSolids();
        paintEye();
        gl.depthMask(false);
        drawLobes(2);
      }
      if (counts.sector) {
        if (sectorsOnTop(V)) gl.disable(gl.DEPTH_TEST);
        use('sector', uniforms);
        drawInstances(counts.sector);
        gl.enable(gl.DEPTH_TEST);
      }
      if (planes) {
        const { tint, fill, edge } = planeLook(V),
          count = store(
            'plane',
            projectedPlanes(V, view).map(({ corners, sides }) => [
              ...corners.flatMap(({ x, y, z }) => [x, y, z]),
              ...sides.flatMap(({ ax, ay, a0 }) => [ax, ay, a0])
            ])
          );
        bindImage(layers);
        gl.colorMask(true, true, true, true);
        gl.clearColor(0, 0, 0, 0);
        gl.clear(gl.COLOR_BUFFER_BIT);
        gl.blendFunc(gl.ONE, gl.ONE);
        if (count) {
          use('plane', uniforms);
          drawInstances(count);
        }
        bindImage(scene);
        paintEye();
        gl.disable(gl.DEPTH_TEST);
        gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
        gl.bindTexture(gl.TEXTURE_2D, layers.texture);
        use('tint', { image: 0, tint: tint.map(x => x / 255), opacity: [fill, edge] });
        drawScreen();
      }
    });
    gl.invalidateFramebuffer(gl.FRAMEBUFFER, [gl.DEPTH_ATTACHMENT]);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, width, height);
    gl.colorMask(true, true, true, true);
    gl.disable(gl.DEPTH_TEST);
    gl.disable(gl.BLEND);
    gl.bindTexture(gl.TEXTURE_2D, scene.texture);
    use('resolve', { image: 0 });
    drawScreen();
    if (!exporting) pace.watch();
    context.setTransform(1, 0, 0, 1, 0, 0);
    context.drawImage(canvas, 0, 0);
    if (!exporting) pace.end(performance.now() - started);
    return !gl.isContextLost();
  }
  return Object.freeze({
    prepare,
    draw,
    get ready() {
      return state === 'ready';
    }
  });
}
