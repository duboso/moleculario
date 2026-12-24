/* Faz algo quando a página já abriu e está ociosa. */
export function whenIdle(task) {
  if (window.requestIdleCallback) window.requestIdleCallback(() => task(), { timeout: 3000 });
  else setTimeout(task, 1000);
}
