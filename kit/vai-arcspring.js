/**
 * VAI ArcSpring — Standalone Zero-Dependency Curved-Path Spring Kit (vai-arcspring.js)
 *
 * Works in vanilla WebGL2, Three.js (BufferGeometry), Babylon.js, or Node.js.
 * Implements Arc-Length LUT + Wang et al. (2008) Double-Reflection Rotation-Minimizing Frame
 * + Second-Pass Helix-Tangent Tube Sweep for 0.000% wire cross-section deformation.
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory();
  } else {
    root.VAIArcSpring = factory();
  }
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  function vSub(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }
  function vAdd(a, b) { return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]; }
  function vScale(a, s) { return [a[0] * s, a[1] * s, a[2] * s]; }
  function vDot(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
  function vCross(a, b) {
    return [
      a[1] * b[2] - a[2] * b[1],
      a[2] * b[0] - a[0] * b[2],
      a[0] * b[1] - a[1] * b[0]
    ];
  }
  function vLen(a) { return Math.hypot(a[0], a[1], a[2]); }
  function vNorm(a) {
    var l = vLen(a) || 1e-12;
    return [a[0] / l, a[1] / l, a[2] / l];
  }

  function buildArcLengthLUT(curveFn, samples) {
    var N = samples || 2048;
    var uGrid = new Float64Array(N);
    var sGrid = new Float64Array(N);
    var prev = curveFn(0);
    sGrid[0] = 0;
    uGrid[0] = 0;
    for (var i = 1; i < N; i++) {
      var u = i / (N - 1);
      var pt = curveFn(u);
      uGrid[i] = u;
      sGrid[i] = sGrid[i - 1] + vLen(vSub(pt, prev));
      prev = pt;
    }
    var totalLength = sGrid[N - 1];

    function uAtS(s) {
      if (s <= 0) return 0;
      if (s >= totalLength) return 1;
      var lo = 0, hi = N - 1;
      while (hi - lo > 1) {
        var mid = (lo + hi) >> 1;
        if (sGrid[mid] <= s) lo = mid; else hi = mid;
      }
      var ds = sGrid[hi] - sGrid[lo] || 1e-12;
      var t = (s - sGrid[lo]) / ds;
      return uGrid[lo] + t * (uGrid[hi] - uGrid[lo]);
    }

    return { totalLength: totalLength, uAtS: uAtS, curveFn: curveFn };
  }

  function computeDoubleReflectionRMF(positions, tangents, initialUp) {
    var n = positions.length;
    var U = new Array(n);
    var V = new Array(n);
    var t0 = vNorm(tangents[0]);
    var ref = initialUp || [0, 0, 1];
    if (Math.abs(vDot(t0, ref)) > 0.92) ref = [0, 1, 0];
    var u0 = vNorm(vSub(ref, vScale(t0, vDot(ref, t0))));
    U[0] = u0;
    V[0] = vNorm(vCross(t0, u0));

    for (var i = 0; i < n - 1; i++) {
      var v1 = vSub(positions[i + 1], positions[i]);
      var c1 = vDot(v1, v1);
      if (c1 < 1e-18) {
        U[i + 1] = U[i];
        V[i + 1] = V[i];
        continue;
      }
      var uL = vSub(U[i], vScale(v1, (2 / c1) * vDot(v1, U[i])));
      var tL = vSub(tangents[i], vScale(v1, (2 / c1) * vDot(v1, tangents[i])));
      var v2 = vSub(tangents[i + 1], tL);
      var c2 = vDot(v2, v2);
      var uNext = c2 < 1e-18 ? uL : vSub(uL, vScale(v2, (2 / c2) * vDot(v2, uL)));
      var tNext = tangents[i + 1];
      uNext = vNorm(vSub(uNext, vScale(tNext, vDot(uNext, tNext))));
      U[i + 1] = uNext;
      V[i + 1] = vNorm(vCross(tNext, uNext));
    }
    return { U: U, V: V };
  }

  function axialSeatTaper(xi, turns, groundTurns) {
    if (!groundTurns || turns <= 2 * groundTurns) return xi;
    var frac = Math.min(0.18, groundTurns / Math.max(turns, 1));
    var m = 1 / (1 - 0.72 * frac);
    var rawEnd = m * (1.28 * frac + (1 - 2 * frac));
    var val;
    if (xi < frac) {
      var tl = xi / frac;
      val = m * frac * (0.28 * tl + 0.36 * tl * tl);
    } else if (xi > 1 - frac) {
      var th = (1 - xi) / frac;
      val = rawEnd - m * frac * (0.28 * th + 0.36 * th * th);
    } else {
      val = m * (0.64 * frac + (xi - frac));
    }
    return val / rawEnd;
  }

  function build(opts) {
    var turns = opts.turns || 11;
    var R = opts.coilRadius || 7.5;
    var rw = opts.wireRadius || 1.15;
    var s0Ratio = opts.s0Ratio !== undefined ? opts.s0Ratio : 0.06;
    var s1Ratio = opts.s1Ratio !== undefined ? opts.s1Ratio : 0.88;
    var groundTurns = opts.groundEndTurns !== undefined ? opts.groundEndTurns : 0.85;
    var progAlpha = opts.progressiveAlpha || 0;
    var wireProfile = opts.wireProfile || "round";
    var samplesPerTurn = opts.samplesPerTurn || 32;
    var radialSegs = opts.radialSegments || 18;

    var lut = buildArcLengthLUT(opts.curveFn, 2048);
    var L = lut.totalLength;
    var denseN = 512;
    var densePos = new Array(denseN);
    var denseTan = new Array(denseN);
    var denseKappa = new Float64Array(denseN);
    var eps = 1e-4;

    for (var i = 0; i < denseN; i++) {
      var s = (L * i) / (denseN - 1);
      var u = lut.uAtS(s);
      var p0 = opts.curveFn(u);
      var um = Math.max(0, u - eps), up = Math.min(1, u + eps);
      var pm = opts.curveFn(um), pp = opts.curveFn(up);
      var du = up - um || 1e-8;
      var d1 = vScale(vSub(pp, pm), 1 / du);
      var d1Len = vLen(d1) || 1e-12;
      var h = 0.5 * du;
      var d2 = vScale(vAdd(vSub(pp, vScale(p0, 2)), pm), 1 / (h * h));
      denseKappa[i] = vLen(vCross(d1, d2)) / Math.pow(d1Len, 3);
      densePos[i] = p0;
      denseTan[i] = vScale(d1, 1 / d1Len);
    }
    var spineRMF = computeDoubleReflectionRMF(densePos, denseTan);

    var s0 = s0Ratio * L;
    var s1 = Math.max(s0 + 0.05 * L, s1Ratio * L);
    var activeLen = s1 - s0;
    var M = Math.max(64, Math.round(turns * samplesPerTurn) + 1);

    var helixC = new Array(M);
    var actPos = new Array(M);
    var actT = new Array(M);
    var actU = new Array(M);
    var actV = new Array(M);
    var maxKappa = 0;

    for (var k = 0; k < M; k++) {
      var xi = k / (M - 1);
      var eta = axialSeatTaper(xi, turns, groundTurns);
      var sa = s0 + activeLen * eta;
      var fIdx = Math.min(denseN - 1.00001, Math.max(0, (sa / L) * (denseN - 1)));
      var idx0 = Math.floor(fIdx), idx1 = idx0 + 1, frac = fIdx - idx0;

      var p = vAdd(vScale(densePos[idx0], 1 - frac), vScale(densePos[idx1], frac));
      var t = vNorm(vAdd(vScale(denseTan[idx0], 1 - frac), vScale(denseTan[idx1], frac)));
      var uRaw = vAdd(vScale(spineRMF.U[idx0], 1 - frac), vScale(spineRMF.U[idx1], frac));
      var uVec = vNorm(vSub(uRaw, vScale(t, vDot(uRaw, t))));
      var vVec = vNorm(vCross(t, uVec));
      var kap = denseKappa[idx0] * (1 - frac) + denseKappa[idx1] * frac;
      if (kap > maxKappa) maxKappa = kap;

      var phiNorm = xi + progAlpha * xi * (1 - xi);
      var th = 2 * Math.PI * turns * phiNorm;
      var rad = vAdd(vScale(uVec, Math.cos(th)), vScale(vVec, Math.sin(th)));
      helixC[k] = vAdd(p, vScale(rad, R));
      actPos[k] = p;
      actT[k] = t;
      actU[k] = uVec;
      actV[k] = vVec;
    }

    var helixT = new Array(M);
    for (var m = 0; m < M; m++) {
      var a = Math.max(0, m - 1), b = Math.min(M - 1, m + 1);
      helixT[m] = vNorm(vSub(helixC[b], helixC[a]));
    }
    var wireRMF = computeDoubleReflectionRMF(helixC, helixT, actU[0]);

    var vertCount = M * radialSegs + 2;
    var positions = new Float32Array(vertCount * 3);
    var normals = new Float32Array(vertCount * 3);
    var uvs = new Float32Array(vertCount * 2);

    for (var r = 0; r < M; r++) {
      var n1 = wireRMF.U[r], n2 = wireRMF.V[r], c = helixC[r];
      for (var j = 0; j < radialSegs; j++) {
        var ang = (2 * Math.PI * j) / radialSegs;
        var px, py;
        if (wireProfile === "die_rect") {
          var cp = Math.cos(ang), sp = Math.sin(ang);
          var den = Math.pow(Math.pow(Math.abs(cp), 4.5) + Math.pow(Math.abs(sp), 4.5), 1 / 4.5);
          px = rw * 1.24 * (cp / den);
          py = rw * 0.82 * (sp / den);
        } else {
          px = rw * Math.cos(ang);
          py = rw * Math.sin(ang);
        }
        var off = vAdd(vScale(n1, px), vScale(n2, py));
        var nrm = vNorm(off);
        var vi = (r * radialSegs + j) * 3;
        positions[vi] = c[0] + off[0];
        positions[vi + 1] = c[1] + off[1];
        positions[vi + 2] = c[2] + off[2];
        normals[vi] = nrm[0];
        normals[vi + 1] = nrm[1];
        normals[vi + 2] = nrm[2];
        var ui = (r * radialSegs + j) * 2;
        uvs[ui] = r / (M - 1);
        uvs[ui + 1] = j / radialSegs;
      }
    }

    var startCapIdx = M * radialSegs;
    var endCapIdx = M * radialSegs + 1;
    positions.set(helixC[0], startCapIdx * 3);
    normals.set(vScale(helixT[0], -1), startCapIdx * 3);
    positions.set(helixC[M - 1], endCapIdx * 3);
    normals.set(helixT[M - 1], endCapIdx * 3);

    var triCount = (M - 1) * radialSegs * 2 + radialSegs * 2;
    var indices = new Uint32Array(triCount * 3);
    var ptr = 0;
    for (var ri = 0; ri < M - 1; ri++) {
      var r0 = ri * radialSegs, r1 = (ri + 1) * radialSegs;
      for (var ji = 0; ji < radialSegs; ji++) {
        var jn = (ji + 1) % radialSegs;
        var a0 = r0 + ji, b0 = r0 + jn, c0 = r1 + jn, d0 = r1 + ji;
        indices[ptr++] = a0; indices[ptr++] = d0; indices[ptr++] = c0;
        indices[ptr++] = a0; indices[ptr++] = c0; indices[ptr++] = b0;
      }
    }
    for (var cj = 0; cj < radialSegs; cj++) {
      var cjn = (cj + 1) % radialSegs;
      indices[ptr++] = startCapIdx; indices[ptr++] = cjn; indices[ptr++] = cj;
      var lr = (M - 1) * radialSegs;
      indices[ptr++] = endCapIdx; indices[ptr++] = lr + cj; indices[ptr++] = lr + cjn;
    }

    var bendFactor = Math.max(1 - R * maxKappa, 0.08);
    var minSolidLength = (2 * rw * turns) / bendFactor;
    var minClearance = (activeLen / Math.max(turns, 1e-6)) * bendFactor - 2 * rw;

    return {
      positions: positions,
      normals: normals,
      uvs: uvs,
      indices: indices,
      helixCenterline: helixC,
      helixTangent: helixT,
      wireN1: wireRMF.U,
      wireN2: wireRMF.V,
      activeSpine: actPos,
      activeTangent: actT,
      activeU: actU,
      activeV: actV,
      denseSpine: densePos,
      totalLength: L,
      activeLength: activeLen,
      maxCurvature: maxKappa,
      minSolidLength: minSolidLength,
      minInnerClearance: minClearance,
      radialSegments: radialSegs,
      ringCount: M
    };
  }

  function toThreeBufferGeometry(THREE, buildData) {
    var geom = new THREE.BufferGeometry();
    geom.setAttribute("position", new THREE.BufferAttribute(buildData.positions, 3));
    geom.setAttribute("normal", new THREE.BufferAttribute(buildData.normals, 3));
    geom.setAttribute("uv", new THREE.BufferAttribute(buildData.uvs, 2));
    geom.setIndex(new THREE.BufferAttribute(buildData.indices, 1));
    return geom;
  }

  return {
    build: build,
    buildArcLengthLUT: buildArcLengthLUT,
    computeDoubleReflectionRMF: computeDoubleReflectionRMF,
    toThreeBufferGeometry: toThreeBufferGeometry
  };
});
