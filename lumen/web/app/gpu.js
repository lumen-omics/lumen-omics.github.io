// Drawing. One interface, two back ends: WebGPU, and WebGL 2 where WebGPU is missing.
//   points     instanced discs (spheres in 3D), or a Voronoi tiling by cone depth in 2D
//   image      the tissue picture under the points
//   triangles  lit surfaces and flat arrows
// The alpha byte of a point color is its priority: 0 hidden, 1 dimmed, higher values in front (2D).

let gpu = null;
export let backend = '', adapterName = '';

export async function start(prefer) {
  if (prefer !== 'webgl' && navigator.gpu) {
    try {
      const adapter = await navigator.gpu.requestAdapter({ powerPreference: 'high-performance' });
      if (adapter) {
        const top = adapter.limits.maxBufferSize;
        const device = await adapter.requestDevice({ requiredLimits: { maxBufferSize: top } });
        gpu = { adapter, device, format: navigator.gpu.getPreferredCanvasFormat() };
        if (prefer !== 'offscreen') await probe(gpu);
        const i = adapter.info || {};
        adapterName = [i.vendor, i.architecture, i.description].filter(Boolean).join(' ');
        pipelines(gpu);
        backend = 'WebGPU';
        return;
      }
    } catch (e) {
      console.warn('WebGPU is not usable here:', e.message);
      gpu = null;
    }
  }
  // After a lost WebGPU device the browser restarts its graphics process, and WebGL can fail for a moment.
  let gl = null;
  for (let i = 0; !gl && i < 6; i++) { if (i) await new Promise((r) => setTimeout(r, 150 * i)); gl = document.createElement('canvas').getContext('webgl2'); }
  if (!gl) throw Error('This browser has neither WebGPU nor WebGL 2, so Lumen cannot draw.');
  const info = gl.getExtension('WEBGL_debug_renderer_info');
  adapterName = info ? gl.getParameter(info.UNMASKED_RENDERER_WEBGL) : '';
  gl.getExtension('WEBGL_lose_context')?.loseContext();
  backend = 'WebGL 2';
}

/** Some systems offer a device that is lost at the first canvas. Find out before the views depend on it. */
async function probe({ device, format }) {
  const c = document.createElement('canvas').getContext('webgpu');
  c.canvas.width = c.canvas.height = 8;
  c.configure({ device, format, alphaMode: 'opaque' });
  const enc = device.createCommandEncoder();
  enc.beginRenderPass({ colorAttachments: [{ view: c.getCurrentTexture().createView(), clearValue: [0, 0, 0, 1], loadOp: 'clear', storeOp: 'store' }] }).end();
  device.queue.submit([enc.finish()]);
  const wait = device.queue.onSubmittedWorkDone().then(() => new Promise((r) => setTimeout(r, 60)));
  const lost = await Promise.race([device.lost, wait]);
  c.unconfigure();
  if (lost) throw Error(lost.message);
  device.lost.then((e) => e.reason !== 'destroyed' && dispatchEvent(new CustomEvent('lumen-gpu-lost')));
}

const WGSL = /* wgsl */ `
struct U { m: mat4x4f, view: vec2f, unit: f32, size: f32, rect: vec4f, tint: vec4f, flags: vec4f, light: vec4f };
@group(0) @binding(0) var<uniform> u: U;
struct P { @builtin(position) at: vec4f, @location(0) uv: vec2f, @location(1) color: vec3f, @location(2) fog: f32, @location(3) base: f32 };
// flags: x three dimensions, y tiling, z point opacity, w fog depth scale
@vertex fn point(@builtin(vertex_index) v: u32, @location(0) p: vec3f, @location(1) c: vec4f) -> P {
  let q = vec2f(f32(v & 1u), f32(v >> 1u)) * 2.0 - 1.0;
  var at = u.m * vec4f(p, 1.0);
  var r = u.size * u.unit / at.w;
  if (u.flags.x > 0.5 && c.a < 0.006) { r *= 0.6; }
  r = max(r, 0.75);
  var o: P;
  o.uv = q * (1.0 + 1.0 / r);
  o.at = vec4f(at.xy + q * (r + 1.0) * 2.0 / u.view * at.w, at.z, at.w);
  o.base = 1.0 - c.a * 0.5;
  if (u.flags.x < 0.5) { o.at.z = o.base * 0.98; }
  if (c.a == 0.0) { o.at = vec4f(2.0, 2.0, 2.0, 1.0); }
  o.fog = clamp((at.w - u.light.w) * u.flags.w, 0.0, 1.0);
  o.color = c.rgb;
  return o;
}
@fragment fn disc(i: P) -> @location(0) vec4f {
  let d = length(i.uv);
  let w = fwidth(d);
  var a = 1.0 - smoothstep(1.0 - w, 1.0 + w * 0.3, d);
  if (w > 0.7) { a = 1.0 - step(1.2, d); } // marks near one pixel stay solid
  if (a <= 0.01) { discard; }
  var c = i.color;
  if (u.flags.x > 0.5) { c = c * (1.0 - 0.38 * min(d * d, 1.0)); c = mix(c, u.tint.rgb, i.fog * 0.62); }
  return vec4f(c, a * u.flags.z);
}
struct T { @builtin(frag_depth) z: f32, @location(0) c: vec4f };
@fragment fn tile(i: P) -> T {
  let d = dot(i.uv, i.uv);
  if (d > 1.0) { discard; }
  return T(d * 0.98, vec4f(i.color * (1.06 - 0.3 * d), u.flags.z));
}
struct I { @builtin(position) at: vec4f, @location(0) uv: vec2f };
@group(0) @binding(1) var tex: texture_2d<f32>;
@group(0) @binding(2) var smp: sampler;
@vertex fn quad(@builtin(vertex_index) v: u32) -> I {
  let q = vec2f(f32(v & 1u), f32(v >> 1u));
  var o: I;
  o.at = u.m * vec4f(mix(u.rect.xy, u.rect.zw, q), 0.0, 1.0);
  o.at.z = 0.999;
  o.uv = q;
  return o;
}
@fragment fn picture(i: I) -> @location(0) vec4f { return vec4f(mix(u.tint.rgb, textureSample(tex, smp, i.uv).rgb, u.tint.a), 1.0); }
struct S { @builtin(position) at: vec4f, @location(0) n: vec3f, @location(1) c: vec4f };
@vertex fn face(@location(0) p: vec3f, @location(1) n: vec3f, @location(2) c: vec4f) -> S {
  var o: S;
  o.at = u.m * vec4f(p, 1.0);
  if (u.flags.x < 0.5) { o.at.z = 0.0; }
  o.n = n; o.c = c;
  return o;
}
@fragment fn lit(i: S) -> @location(0) vec4f {
  if (u.flags.x < 0.5) { return vec4f(i.c.rgb * i.c.a, i.c.a); }
  let s = abs(dot(normalize(i.n), u.light.xyz));
  let a = clamp(i.c.a * (1.5 - s), 0.0, 1.0);
  return vec4f(i.c.rgb * (0.5 + 0.5 * s) * a, a);
}`;

function pipelines(g) {
  const { device, format } = g, module = device.createShaderModule({ code: WGSL });
  const vis = GPUShaderStage.VERTEX | GPUShaderStage.FRAGMENT;
  g.plain = device.createBindGroupLayout({ entries: [{ binding: 0, visibility: vis, buffer: {} }] });
  g.textured = device.createBindGroupLayout({ entries: [{ binding: 0, visibility: vis, buffer: {} }, { binding: 1, visibility: vis, texture: {} }, { binding: 2, visibility: vis, sampler: {} }] });
  const buffers = [
    { arrayStride: 12, stepMode: 'instance', attributes: [{ shaderLocation: 0, offset: 0, format: 'float32x3' }] },
    { arrayStride: 4, stepMode: 'instance', attributes: [{ shaderLocation: 1, offset: 0, format: 'unorm8x4' }] },
  ];
  const mesh = [{ arrayStride: 28, attributes: [{ shaderLocation: 0, offset: 0, format: 'float32x3' }, { shaderLocation: 1, offset: 12, format: 'float32x3' }, { shaderLocation: 2, offset: 24, format: 'unorm8x4' }] }];
  const over = { color: { srcFactor: 'one', dstFactor: 'one-minus-src-alpha' }, alpha: { srcFactor: 'one', dstFactor: 'one-minus-src-alpha' } };
  const make = (layout, vertex, fragment, bufs, depthWriteEnabled, more = {}, blend) =>
    device.createRenderPipeline({
      layout: device.createPipelineLayout({ bindGroupLayouts: [layout] }),
      vertex: { module, entryPoint: vertex, buffers: bufs },
      fragment: { module, entryPoint: fragment, targets: [{ format, blend }] },
      primitive: { topology: vertex === 'face' ? 'triangle-list' : 'triangle-strip' },
      depthStencil: { format: 'depth24plus', depthWriteEnabled, depthCompare: 'less-equal' },
      multisample: { count: 4, ...more },
    });
  g.disc = make(g.plain, 'point', 'disc', buffers, true, { alphaToCoverageEnabled: true });
  g.tile = make(g.plain, 'point', 'tile', buffers, true, { alphaToCoverageEnabled: true });
  g.picture = make(g.textured, 'quad', 'picture', [], false);
  g.face = make(g.plain, 'face', 'lit', mesh, false, {}, over);
  g.sampler = device.createSampler({ magFilter: 'linear', minFilter: 'linear' });
}

const interleave = (tri, color, flat) => {
  // 28 bytes a vertex: position, normal, color. Smooth normals by averaging equal positions.
  const n = tri.length / 3, f = new Float32Array(n * 7), u = new Uint8Array(f.buffer), sum = new Map();
  const key = (i) => `${tri[i * 3].toFixed(2)},${tri[i * 3 + 1].toFixed(2)},${tri[i * 3 + 2].toFixed(2)}`;
  for (let i = 0; i < n; i += 3) {
    const p = (k, c) => tri[(i + k) * 3 + c], a = [0, 1, 2].map((c) => p(1, c) - p(0, c)), b = [0, 1, 2].map((c) => p(2, c) - p(0, c));
    const m = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    for (let k = 0; k < 3; k++) {
      f.set(tri.subarray((i + k) * 3, (i + k) * 3 + 3), (i + k) * 7);
      if (flat) continue;
      const s = sum.get(key(i + k));
      if (s) for (let c = 0; c < 3; c++) s[c] += m[c];
      else sum.set(key(i + k), [...m]);
    }
  }
  for (let i = 0; i < n; i++) {
    if (!flat) { const s = sum.get(key(i)), l = Math.hypot(...s) || 1; f.set(s.map((v) => v / l), i * 7 + 3); }
    u.set(color, i * 28 + 24);
  }
  return f;
};

/** A canvas that shows points, an optional picture and optional triangles. */
export class Scene {
  constructor(canvas) {
    this.canvas = canvas;
    this.n = 0;
    this.meshes = new Map();
    this.uniform = new Float32Array(36);
    if (gpu) {
      this.context = canvas.getContext('webgpu');
      this.context.configure({ device: gpu.device, format: gpu.format, alphaMode: 'opaque' });
      this.u = gpu.device.createBuffer({ size: 144, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
      this.bind = gpu.device.createBindGroup({ layout: gpu.plain, entries: [{ binding: 0, resource: { buffer: this.u } }] });
    } else this.gl = new GL(canvas);
  }
  buffer(old, data) {
    if (old && old.size === data.byteLength) { gpu.device.queue.writeBuffer(old, 0, data); return old; }
    old?.destroy();
    const b = gpu.device.createBuffer({ size: Math.max(4, data.byteLength), usage: GPUBufferUsage.VERTEX | GPUBufferUsage.COPY_DST });
    if (data.byteLength) gpu.device.queue.writeBuffer(b, 0, data);
    return b;
  }
  points(xyz) {
    this.n = xyz.length / 3;
    if (gpu) this.pos = this.buffer(this.pos, xyz);
    else this.gl.upload('pos', xyz);
  }
  colors(rgba) {
    if (gpu) this.col = this.buffer(this.col, rgba);
    else this.gl.upload('col', rgba);
  }
  picture(bitmap, rect) {
    this.rect = rect;
    if (!bitmap) return void (this.hasImage = false);
    this.hasImage = true;
    if (!gpu) return this.gl.texture(bitmap);
    const size = [bitmap.width, bitmap.height];
    const t = gpu.device.createTexture({ size, format: 'rgba8unorm', usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST | GPUTextureUsage.RENDER_ATTACHMENT });
    gpu.device.queue.copyExternalImageToTexture({ source: bitmap }, { texture: t }, size);
    this.imageBind = gpu.device.createBindGroup({ layout: gpu.textured, entries: [{ binding: 0, resource: { buffer: this.u } }, { binding: 1, resource: t.createView() }, { binding: 2, resource: gpu.sampler }] });
  }
  mesh(name, tri, color, flat = false) {
    const old = this.meshes.get(name);
    if (old && gpu) old.buf.destroy();
    this.meshes.delete(name);
    if (!tri?.length) return;
    const data = interleave(tri, color, flat);
    this.meshes.set(name, { n: tri.length / 3, buf: gpu ? this.buffer(null, data) : this.gl.make(data) });
  }
  /** o: matrix, unit, size, back [r,g,b], three, tiles, opacity, image opacity, fog, light */
  draw(o, off) {
    const canvas = off ? { width: off.w, height: off.h } : this.canvas, u = this.uniform;
    u.set(o.matrix, 0);
    u.set([canvas.width, canvas.height, o.unit, o.size], 16);
    u.set(this.rect || [0, 0, 1, 1], 20);
    u.set([...o.back, o.image ?? 1], 24);
    u.set([+!!o.three, +!!o.tiles, o.opacity ?? 1, o.fog?.[1] || 0], 28);
    u.set([...(o.light || [0, 0, 1]), o.fog?.[0] || 0], 32);
    if (!canvas.width || !canvas.height) return;
    if (!gpu) return this.gl.draw(this, o);
    const { device } = gpu, size = [canvas.width, canvas.height];
    device.queue.writeBuffer(this.u, 0, u);
    if (!off && (!this.msaa || this.w !== size[0] || this.h !== size[1])) {
      this.msaa?.destroy(); this.depth?.destroy();
      [this.w, this.h] = size;
      const usage = GPUTextureUsage.RENDER_ATTACHMENT;
      this.msaa = device.createTexture({ size, format: gpu.format, sampleCount: 4, usage });
      this.depth = device.createTexture({ size, format: 'depth24plus', sampleCount: 4, usage });
    }
    const enc = device.createCommandEncoder();
    const pass = enc.beginRenderPass({
      colorAttachments: [{ view: (off || this).msaa.createView(), resolveTarget: (off?.target || this.context.getCurrentTexture()).createView(), clearValue: [...o.back, 1], loadOp: 'clear', storeOp: 'discard' }],
      depthStencilAttachment: { view: (off || this).depth.createView(), depthClearValue: 1, depthLoadOp: 'clear', depthStoreOp: 'discard' },
    });
    if (this.hasImage && o.image > 0 && !o.three) { pass.setPipeline(gpu.picture); pass.setBindGroup(0, this.imageBind); pass.draw(4); }
    pass.setBindGroup(0, this.bind);
    if (this.n && this.col && o.opacity !== 0) {
      pass.setPipeline(o.tiles && !o.three ? gpu.tile : gpu.disc);
      pass.setVertexBuffer(0, this.pos); pass.setVertexBuffer(1, this.col);
      pass.draw(4, this.n);
    }
    if (this.meshes.size) { pass.setPipeline(gpu.face); for (const m of this.meshes.values()) { pass.setVertexBuffer(0, m.buf); pass.draw(m.n); } }
    pass.end();
    device.queue.submit([enc.finish()]);
  }
  /** Draw at any size into a 2D canvas: for figures. `o` is made for that size. */
  async capture(o, w, h) {
    const out = document.createElement('canvas');
    out.width = w; out.height = h;
    const c = out.getContext('2d');
    if (!gpu) {
      const { canvas } = this, was = [canvas.width, canvas.height];
      canvas.width = w; canvas.height = h;
      this.draw(o);
      c.drawImage(canvas, 0, 0);
      [canvas.width, canvas.height] = was;
      return out;
    }
    const { device } = gpu, usage = GPUTextureUsage.RENDER_ATTACHMENT, size = [w, h], row = Math.ceil((w * 4) / 256) * 256;
    const target = device.createTexture({ size, format: gpu.format, usage: usage | GPUTextureUsage.COPY_SRC });
    const own = { msaa: device.createTexture({ size, format: gpu.format, sampleCount: 4, usage }), depth: device.createTexture({ size, format: 'depth24plus', sampleCount: 4, usage }) };
    const buf = device.createBuffer({ size: row * h, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
    this.draw(o, { ...own, target, w, h });
    const enc = device.createCommandEncoder();
    enc.copyTextureToBuffer({ texture: target }, { buffer: buf, bytesPerRow: row }, size);
    device.queue.submit([enc.finish()]);
    await buf.mapAsync(GPUMapMode.READ);
    const src = new Uint8Array(buf.getMappedRange()), img = c.createImageData(w, h), swap = gpu.format.startsWith('bgra');
    for (let y = 0; y < h; y++) for (let x = 0, i = y * row, j = y * w * 4; x < w; x++, i += 4, j += 4) { img.data[j] = src[i + (swap ? 2 : 0)]; img.data[j + 1] = src[i + 1]; img.data[j + 2] = src[i + (swap ? 0 : 2)]; img.data[j + 3] = 255; }
    c.putImageData(img, 0, 0);
    for (const t of [target, own.msaa, own.depth, buf]) t.destroy();
    return out;
  }
  /** Draw and wait until the GPU has finished: for frame timing. */
  async timed(o) {
    const t = performance.now();
    this.draw(o);
    if (gpu) await gpu.device.queue.onSubmittedWorkDone();
    else this.gl.finish();
    return performance.now() - t;
  }
  free() {
    if (gpu) { for (const b of [this.pos, this.col, this.u, this.msaa, this.depth, ...[...this.meshes.values()].map((m) => m.buf)]) b?.destroy(); this.context.unconfigure(); }
    else this.gl.free();
  }
}

// ------------------------------------------------------------------ WebGL 2

const HEAD = `#version 300 es
precision highp float;
uniform mat4 m; uniform vec4 v, rect, tint, flags, light;`;
const GLSL = {
  point: [`${HEAD}
layout(location=0) in vec3 p; layout(location=1) in vec4 c;
out vec2 uv; out vec3 color; out float fog;
void main() {
  vec2 q = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1)) * 2.0 - 1.0;
  vec4 at = m * vec4(p, 1.0);
  float r = v.w * v.z / at.w;
  if (flags.x > 0.5 && c.a < 0.006) r *= 0.6;
  r = max(r, 0.75);
  uv = q * (1.0 + 1.0 / r);
  float z = flags.x > 0.5 ? at.z * 2.0 - at.w : (1.0 - c.a * 0.5) * 0.98 * 2.0 - 1.0;
  gl_Position = vec4(at.xy + q * (r + 1.0) * 2.0 / v.xy * at.w, z, at.w);
  if (c.a == 0.0) gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
  fog = clamp((at.w - light.w) * flags.w, 0.0, 1.0); color = c.rgb;
}`, `${HEAD}
in vec2 uv; in vec3 color; in float fog; out vec4 o;
void main() {
  float d = length(uv), w = fwidth(d);
  if (flags.y > 0.5 && flags.x < 0.5) {
    if (d > 1.0) discard;
    gl_FragDepth = d * d * 0.98; o = vec4(color * (1.06 - 0.3 * d * d), flags.z); return;
  }
  gl_FragDepth = gl_FragCoord.z;
  float a = w > 0.7 ? 1.0 - step(1.2, d) : 1.0 - smoothstep(1.0 - w, 1.0 + w * 0.3, d);
  if (a <= 0.01) discard;
  vec3 c = color;
  if (flags.x > 0.5) c = mix(c * (1.0 - 0.38 * min(d * d, 1.0)), tint.rgb, fog * 0.62);
  o = vec4(c, a * flags.z);
}`],
  // The same small round points, flat views only: one corner per cell instead of four, and no depth written by hand. Much faster without a graphics card.
  dot: [`${HEAD}
layout(location=0) in vec3 p; layout(location=1) in vec4 c;
flat out vec3 color; flat out float r;
void main() {
  vec4 at = m * vec4(p, 1.0);
  r = max(v.w * v.z / at.w, 0.75);
  gl_Position = c.a == 0.0 ? vec4(2.0, 2.0, 2.0, 1.0) : vec4(at.xy, ((1.0 - c.a * 0.5) * 0.98 * 2.0 - 1.0) * at.w, at.w);
  gl_PointSize = 2.0 * (r + 1.0); color = c.rgb;
}`, `${HEAD}
flat in vec3 color; flat in float r; out vec4 o;
void main() {
  float d = length(gl_PointCoord * 2.0 - 1.0) * (1.0 + 1.0 / r), w = 1.0 / r;
  float a = w > 0.7 ? 1.0 - step(1.2, d) : 1.0 - smoothstep(1.0 - w * 0.5, 1.0 + w * 0.5, d);
  if (a <= 0.01) discard;
  o = vec4(color, a * flags.z);
}`],
  quad: [`${HEAD}
out vec2 uv;
void main() {
  uv = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1));
  gl_Position = m * vec4(mix(rect.xy, rect.zw, uv), 0.0, 1.0); gl_Position.z = 0.998;
}`, `${HEAD}
uniform sampler2D tex; in vec2 uv; out vec4 o;
void main() { o = vec4(mix(tint.rgb, texture(tex, uv).rgb, tint.a), 1.0); }`],
  face: [`${HEAD}
layout(location=0) in vec3 p; layout(location=1) in vec3 n; layout(location=2) in vec4 c;
out vec3 nn; out vec4 cc;
void main() { vec4 at = m * vec4(p, 1.0); gl_Position = vec4(at.xy, flags.x > 0.5 ? at.z * 2.0 - at.w : -1.0, at.w); nn = n; cc = c; }`, `${HEAD}
in vec3 nn; in vec4 cc; out vec4 o;
void main() {
  if (flags.x < 0.5) { o = vec4(cc.rgb * cc.a, cc.a); return; }
  float s = abs(dot(normalize(nn), light.xyz)), a = clamp(cc.a * (1.5 - s), 0.0, 1.0);
  o = vec4(cc.rgb * (0.5 + 0.5 * s) * a, a);
}`],
};
class GL {
  constructor(canvas) {
    const gl = (this.gl = canvas.getContext('webgl2', { antialias: true, alpha: false, preserveDrawingBuffer: false }));
    if (!gl) throw Object.assign(Error(GL.any ? 'Too many views are open for this browser. Close one and try again.' : 'This browser cannot draw the cells, because WebGL 2 is switched off. Turn on graphics acceleration in the browser settings. The analyses and tables work without it.'), { drawing: true });
    GL.any = true;
    this.buf = {};
    this.prog = {};
    for (const [name, [vs, fs]] of Object.entries(GLSL)) {
      const p = gl.createProgram();
      for (const [type, text] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
        const s = gl.createShader(type);
        gl.shaderSource(s, text); gl.compileShader(s); gl.attachShader(p, s);
        if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
      }
      gl.linkProgram(p);
      this.prog[name] = { p, at: Object.fromEntries(['m', 'v', 'rect', 'tint', 'flags', 'light'].map((k) => [k, gl.getUniformLocation(p, k)])) };
    }
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
  }
  make(data) { const { gl } = this, b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW); return b; }
  upload(name, data) { const { gl } = this; this.buf[name] ||= gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, this.buf[name]); gl.bufferData(gl.ARRAY_BUFFER, data, gl.DYNAMIC_DRAW); }
  texture(bitmap) {
    const { gl } = this;
    this.tex ||= gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, this.tex);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, bitmap);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.LINEAR);
    for (const k of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, k, gl.CLAMP_TO_EDGE);
  }
  use(name, u) {
    const { gl } = this, { p, at } = this.prog[name];
    gl.useProgram(p);
    gl.uniformMatrix4fv(at.m, false, u.subarray(0, 16));
    ['v', 'rect', 'tint', 'flags', 'light'].forEach((k, i) => gl.uniform4fv(at[k], u.subarray(16 + 4 * i, 20 + 4 * i)));
  }
  attribute(i, size, type, norm, stride, offset, step) { const { gl } = this; gl.enableVertexAttribArray(i); gl.vertexAttribPointer(i, size, type, norm, stride, offset); gl.vertexAttribDivisor(i, step); }
  draw(s, o) {
    const { gl } = this, u = s.uniform;
    gl.viewport(0, 0, s.canvas.width, s.canvas.height);
    gl.clearColor(...o.back, 1); gl.depthMask(true); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT); gl.disable(gl.BLEND);
    for (let i = 0; i < 3; i++) gl.disableVertexAttribArray(i);
    if (s.hasImage && o.image > 0 && !o.three) { gl.depthMask(false); this.use('quad', u); gl.bindTexture(gl.TEXTURE_2D, this.tex); gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4); gl.depthMask(true); }
    if (s.n && this.buf.col && o.opacity !== 0) {
      const dot = !o.three && !o.tiles && o.size * o.unit < 6, step = dot ? 0 : 1;
      this.use(dot ? 'dot' : 'point', u);
      gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.buf.pos); this.attribute(0, 3, gl.FLOAT, false, 12, 0, step);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.buf.col); this.attribute(1, 4, gl.UNSIGNED_BYTE, true, 4, 0, step);
      if (dot) gl.drawArrays(gl.POINTS, 0, s.n); else gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, s.n);
      gl.disable(gl.SAMPLE_ALPHA_TO_COVERAGE);
    }
    if (s.meshes.size) {
      this.use('face', u); gl.depthMask(false); gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
      for (const m of s.meshes.values()) {
        gl.bindBuffer(gl.ARRAY_BUFFER, m.buf);
        this.attribute(0, 3, gl.FLOAT, false, 28, 0, 0); this.attribute(1, 3, gl.FLOAT, false, 28, 12, 0); this.attribute(2, 4, gl.UNSIGNED_BYTE, true, 28, 24, 0);
        gl.drawArrays(gl.TRIANGLES, 0, m.n);
      }
      gl.depthMask(true);
    }
  }
  finish() { const { gl } = this; gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(4)); }
  free() { this.gl.getExtension('WEBGL_lose_context')?.loseContext(); }
}

// ------------------------------------------------------------------ cameras (column-major matrices, depth 0..1)

export class Camera {
  constructor(three) {
    this.three = three;
    this.x = this.y = this.z = 0;
    this.k = 1; // zoom relative to the fitted view, so panels of any size can share a camera
    this.span = [1, 1];
    this.yaw = 0.6; this.pitch = 0.95; this.dist = 1;
  }
  /** Show the box [lo, hi]. */
  fit(lo, hi) {
    [this.x, this.y, this.z] = lo.map((v, i) => (v + hi[i]) / 2);
    this.span = [hi[0] - lo[0] || 1, hi[1] - lo[1] || 1];
    this.k = 1;
    if (this.three) { this.reach = Math.hypot(...hi.map((v, i) => v - lo[i])) / 2; this.dist = (this.reach / Math.sin(0.3)) * 0.8; }
    this.home = { ...this };
  }
  /** Pixels per unit in 2D for a canvas of w x h pixels. */
  scale(w, h) { return this.k * 0.94 * Math.min(w / this.span[0], h / this.span[1]); }
  axes() {
    const sy = Math.sin(this.yaw), cy = Math.cos(this.yaw), sp = Math.sin(this.pitch), cp = Math.cos(this.pitch);
    return { right: [cy, sy, 0], down: [-sy * cp, cy * cp, -sp], forward: [-sy * sp, cy * sp, cp].map((v) => -v) };
  }
  /** Matrix and pixels per unit at w = 1 for a canvas of w x h pixels. */
  lens(w, h) {
    const m = new Float32Array(16);
    if (!this.three) {
      const s = this.scale(w, h);
      m[0] = (2 * s) / w; m[5] = (-2 * s) / h; m[12] = -this.x * m[0]; m[13] = -this.y * m[5]; m[15] = 1;
      return { m, unit: s };
    }
    const { right, down, forward } = this.axes(), f = Math.min(1, w / h) / Math.tan(0.3), near = this.dist / 50, far = this.dist + this.reach * 3;
    const eye = [this.x, this.y, this.z].map((v, i) => v - forward[i] * this.dist), dot = (a) => a[0] * eye[0] + a[1] * eye[1] + a[2] * eye[2];
    const fx = (f * h) / w, A = far / (far - near), B = -near * A;
    for (let i = 0; i < 3; i++) { m[i * 4] = fx * right[i]; m[i * 4 + 1] = -f * down[i]; m[i * 4 + 2] = A * forward[i]; m[i * 4 + 3] = forward[i]; }
    m[12] = -fx * dot(right); m[13] = f * dot(down); m[14] = -A * dot(forward) + B; m[15] = -dot(forward);
    return { m, unit: (f * h) / 2, light: forward, fog: [this.dist - this.reach * 0.7, 1 / (this.reach * 2)] };
  }
  pan(dx, dy, w, h) {
    if (!this.three) { const s = this.scale(w, h); this.x -= dx / s; this.y -= dy / s; return; }
    const { right, down } = this.axes(), k = (this.dist * 2 * Math.tan(0.3)) / Math.min(w, h);
    [this.x, this.y, this.z] = [this.x, this.y, this.z].map((v, i) => v - (dx * right[i] + dy * down[i]) * k);
  }
  turn(dx, dy) { this.yaw -= dx * 0.008; this.pitch = Math.max(0.02, Math.min(Math.PI - 0.02, this.pitch - dy * 0.008)); }
  zoom(f, px, py, w, h) {
    if (this.three) { this.dist = Math.max(this.reach / 200, Math.min(this.reach * 20, this.dist / f)); return; }
    const ux = px - w / 2, uy = py - h / 2, was = this.scale(w, h);
    this.k = Math.max(0.05, Math.min(3000, this.k * f));
    const s = this.scale(w, h);
    this.x += ux / was - ux / s; this.y += uy / was - uy / s;
  }
  reset() { const { home } = this; Object.assign(this, home, { home }); }
}
/** Screen position of point i, or null behind the camera. */
export function project(l, w, h, x, y, z) {
  const { m } = l, k = m[3] * x + m[7] * y + m[11] * z + m[15];
  if (k <= 0) return null;
  return [((m[0] * x + m[4] * y + m[8] * z + m[12]) / k + 1) * 0.5 * w, (1 - (m[1] * x + m[5] * y + m[9] * z + m[13]) / k) * 0.5 * h, k];
}
