// Girar, deslocar e ampliar a molécula no canvas 3D, com mouse, toque e teclado.
import { mul, orth, rot3 } from '../../modules/math3d.js';
import { $, normalizedWheelDelta } from '../dom.js';

export function bindNavigation(viewer, { canvas, draw3, resetView }) {
  const { V } = viewer;
  const ptrs = new Map();
  let lastPinch = null;
  canvas.addEventListener('contextmenu', e => e.preventDefault());
  canvas.addEventListener('pointerdown', e => {
    canvas.setPointerCapture(e.pointerId);
    ptrs.set(e.pointerId, { x: e.clientX, y: e.clientY, btn: e.button, sh: e.shiftKey });
    lastPinch = null;
  });
  canvas.addEventListener('pointermove', e => {
    const p = ptrs.get(e.pointerId);
    if (!p) return;
    const dx = e.clientX - p.x,
      dy = e.clientY - p.y;
    p.x = e.clientX;
    p.y = e.clientY;
    if (ptrs.size === 2) {
      const [q1, q2] = [...ptrs.values()],
        d = Math.hypot(q1.x - q2.x, q1.y - q2.y),
        cx = (q1.x + q2.x) / 2,
        cy = (q1.y + q2.y) / 2;
      if (lastPinch) {
        V.zoom = Math.max(0.2, Math.min(10, (V.zoom * d) / lastPinch.d));
        V.px += cx - lastPinch.cx;
        V.py += cy - lastPinch.cy;
      }
      lastPinch = { d, cx, cy };
      draw3();
      return;
    }
    if (p.btn === 2 || p.btn === 1 || p.sh) {
      V.px += dx;
      V.py += dy;
    } else V.R = orth(mul(rot3(dx * 0.01, dy * 0.01), V.R));
    draw3();
  });
  const endP = e => {
    ptrs.delete(e.pointerId);
    lastPinch = null;
  };
  canvas.addEventListener('pointerup', endP);
  canvas.addEventListener('pointercancel', endP);
  canvas.addEventListener('lostpointercapture', endP);
  canvas.addEventListener(
    'wheel',
    e => {
      e.preventDefault();
      V.zoom = Math.max(0.2, Math.min(10, V.zoom * Math.exp(-normalizedWheelDelta(e) * 0.0015)));
      draw3();
    },
    { passive: false }
  );
  canvas.addEventListener('dblclick', () => {
    resetView();
    draw3();
  });
  canvas.addEventListener('keydown', event => {
    if (event.altKey || event.ctrlKey || event.metaKey) return;
    let handled = true;
    if (event.key === 'Home') {
      resetView();
      $('#keyboardStatus3d').textContent = 'Vista 3D reiniciada.';
    } else if (event.key.startsWith('Arrow')) {
      const step = 24;
      if (event.shiftKey) {
        if (event.key === 'ArrowLeft') V.px -= step;
        else if (event.key === 'ArrowRight') V.px += step;
        else if (event.key === 'ArrowUp') V.py -= step;
        else V.py += step;
        $('#keyboardStatus3d').textContent = 'Vista 3D deslocada.';
      } else {
        const angle = 0.12,
          ax = event.key === 'ArrowLeft' ? -angle : event.key === 'ArrowRight' ? angle : 0,
          ay = event.key === 'ArrowUp' ? -angle : event.key === 'ArrowDown' ? angle : 0;
        V.R = orth(mul(rot3(ax, ay), V.R));
        $('#keyboardStatus3d').textContent = 'Molécula 3D girada.';
      }
    } else if (event.key === '+' || event.key === '=' || event.key === 'Add') {
      V.zoom = Math.min(10, V.zoom * 1.15);
      $('#keyboardStatus3d').textContent = 'Zoom aumentado.';
    } else if (event.key === '-' || event.key === 'Subtract') {
      V.zoom = Math.max(0.2, V.zoom / 1.15);
      $('#keyboardStatus3d').textContent = 'Zoom reduzido.';
    } else handled = false;
    if (handled) {
      event.preventDefault();
      draw3();
    }
  });
  /* Esquece os ponteiros em uso, quando o canvas é bloqueado no meio de um gesto. */
  function releasePointers() {
    ptrs.clear();
    lastPinch = null;
  }
  return Object.freeze({ releasePointers });
}
