/**
 * Impostor spheres: each atom is a single camera-facing quad; the fragment shader
 * intersects the view ray with the analytic sphere and computes the normal and the
 * correct depth (gl_FragDepth). Cost: 4 vertices per atom instead of hundreds, and
 * perfectly round silhouettes at any zoom level.
 */
import * as THREE from 'three';

const vertexShader = /* glsl */ `
  attribute vec3 instCenter;
  attribute float instRadius;
  attribute vec3 instColor;
  attribute float instFlag;

  varying vec3 vViewCenter;
  varying vec3 vViewPos;
  varying float vRadius;
  varying vec3 vColor;
  varying float vFlag;

  void main() {
    vec4 vc = modelViewMatrix * vec4(instCenter, 1.0);
    vViewCenter = vc.xyz;
    vRadius = instRadius;
    vColor = instColor;
    vFlag = instFlag;
    // Radius of the silhouette projected onto the center plane (perspective)
    float d = length(vc.xyz);
    float s = instRadius * d / sqrt(max(d * d - instRadius * instRadius, 1e-4)) * 1.08;
    // The quad is moved r toward the camera so nearby objects don't clip it
    vec3 toCam = normalize(-vc.xyz);
    vec3 vp = vc.xyz + vec3(position.xy * s, 0.0) + toCam * instRadius;
    // the fragment shader rebuilds the ray direction from this position
    vViewPos = vp;
    gl_Position = projectionMatrix * vec4(vp, 1.0);
  }
`;

const fragmentShader = /* glsl */ `
  uniform mat4 projectionMatrix;
  uniform vec3 lightDir;
  uniform vec3 selectColor;
  uniform vec3 hoverColor;
  uniform vec3 errorColor;
  uniform vec3 warnColor;

  varying vec3 vViewCenter;
  varying vec3 vViewPos;
  varying float vRadius;
  varying vec3 vColor;
  varying float vFlag;

  void main() {
    vec3 dir = normalize(vViewPos);
    float b = dot(dir, vViewCenter);
    float c = dot(vViewCenter, vViewCenter) - vRadius * vRadius;
    float disc = b * b - c;
    if (disc < 0.0) discard;
    float t = b - sqrt(disc);
    vec3 hit = dir * t;
    vec3 n = normalize(hit - vViewCenter);

    vec4 clip = projectionMatrix * vec4(hit, 1.0);
    gl_FragDepth = clamp(clip.z / clip.w * 0.5 + 0.5, 0.0, 1.0);

    vec3 base = vColor;
    vec3 L = normalize(lightDir);
    vec3 V = -dir;
    vec3 H = normalize(L + V);
    float diff = max(dot(n, L), 0.0);
    float spec = pow(max(dot(n, H), 0.0), 48.0) * 0.35;
    float hemi = 0.5 + 0.5 * n.y;
    vec3 col = base * (0.28 + 0.12 * hemi + 0.68 * diff) + vec3(spec);

    // Highlights (glowing rim)
    float rim = pow(1.0 - max(dot(n, V), 0.0), 2.0);
    int flag = int(vFlag + 0.5);
    if (flag == 1) col = mix(col, selectColor, 0.25) + selectColor * rim * 1.2;
    else if (flag == 2) col += hoverColor * rim * 0.9 + hoverColor * 0.08;
    else if (flag == 3) col = mix(col, errorColor, 0.35) + errorColor * rim * 1.2;
    else if (flag == 4) col += warnColor * rim * 1.0;

    // Gamma correction (sRGB output)
    gl_FragColor = vec4(pow(col, vec3(1.0 / 2.2)), 1.0);
  }
`;

export class ImpostorSpheres {
  readonly mesh: THREE.Mesh;
  private geometry: THREE.InstancedBufferGeometry;
  private capacity = 0;
  private center!: THREE.InstancedBufferAttribute;
  private radius!: THREE.InstancedBufferAttribute;
  private color!: THREE.InstancedBufferAttribute;
  private flag!: THREE.InstancedBufferAttribute;
  readonly material: THREE.ShaderMaterial;

  constructor() {
    this.geometry = new THREE.InstancedBufferGeometry();
    this.geometry.setAttribute(
      'position',
      new THREE.Float32BufferAttribute([-1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1, 0], 3),
    );
    this.geometry.setIndex([0, 1, 2, 0, 2, 3]);
    this.material = new THREE.ShaderMaterial({
      vertexShader,
      fragmentShader,
      uniforms: {
        lightDir: { value: new THREE.Vector3(0.4, 0.6, 1.0) },
        selectColor: { value: new THREE.Color('#ffd54a') },
        hoverColor: { value: new THREE.Color('#7fd3ff') },
        errorColor: { value: new THREE.Color('#ff3b3b') },
        warnColor: { value: new THREE.Color('#ffa726') },
      },
    });
    this.mesh = new THREE.Mesh(this.geometry, this.material);
    this.mesh.frustumCulled = false;
    this.ensureCapacity(64);
    this.geometry.instanceCount = 0;
  }

  private ensureCapacity(n: number): void {
    if (n <= this.capacity) return;
    const cap = Math.max(n, this.capacity * 2, 64);
    const mk = (size: number) => {
      const a = new THREE.InstancedBufferAttribute(new Float32Array(cap * size), size);
      a.setUsage(THREE.DynamicDrawUsage);
      return a;
    };
    this.center = mk(3);
    this.radius = mk(1);
    this.color = mk(3);
    this.flag = mk(1);
    this.geometry.setAttribute('instCenter', this.center);
    this.geometry.setAttribute('instRadius', this.radius);
    this.geometry.setAttribute('instColor', this.color);
    this.geometry.setAttribute('instFlag', this.flag);
    this.capacity = cap;
  }

  /** Updates every attribute. Colors are in linear space. */
  set(count: number, fill: (i: number, out: { pos: number[]; radius: number; color: THREE.Color; flag: number }) => void): void {
    this.ensureCapacity(count);
    const tmp = { pos: [0, 0, 0], radius: 1, color: new THREE.Color(), flag: 0 };
    const c = this.center.array as Float32Array, r = this.radius.array as Float32Array;
    const col = this.color.array as Float32Array, f = this.flag.array as Float32Array;
    for (let i = 0; i < count; i++) {
      fill(i, tmp);
      c[3 * i] = tmp.pos[0]; c[3 * i + 1] = tmp.pos[1]; c[3 * i + 2] = tmp.pos[2];
      r[i] = tmp.radius;
      col[3 * i] = tmp.color.r; col[3 * i + 1] = tmp.color.g; col[3 * i + 2] = tmp.color.b;
      f[i] = tmp.flag;
    }
    this.geometry.instanceCount = count;
    this.center.needsUpdate = this.radius.needsUpdate = this.color.needsUpdate = this.flag.needsUpdate = true;
  }

  /** Updates positions only (fast path during simulation). */
  setPositions(count: number, pos: (i: number) => [number, number, number]): void {
    const c = this.center.array as Float32Array;
    for (let i = 0; i < count; i++) {
      const p = pos(i);
      c[3 * i] = p[0]; c[3 * i + 1] = p[1]; c[3 * i + 2] = p[2];
    }
    this.center.needsUpdate = true;
  }

  dispose(): void {
    this.geometry.dispose();
    this.material.dispose();
  }
}
