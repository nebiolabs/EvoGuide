// Help tooltips for the form. Mark a label with data-tip="…" and initTips()
// adds a "?" to its title; hovering or focusing the "?" shows the text in one
// shared floating box, so panels with overflow cannot clip it.

let tip: HTMLDivElement | null = null;
let current: HTMLElement | null = null;

/** Where the "?" goes: after the label's title, before its <small> CLI hint. */
function titleOf(el: HTMLElement): HTMLElement {
  const strong = el.querySelector<HTMLElement>("strong");
  if (strong) return strong;
  if (el.matches(".setting") && el.firstElementChild) return el.firstElementChild as HTMLElement;
  return el;
}

function addIcon(el: HTMLElement) {
  if (el.querySelector(":scope .help")) return;
  const icon = document.createElement("span");
  icon.className = "help";
  icon.tabIndex = 0;
  icon.textContent = "?";
  icon.dataset.tipText = el.dataset.tip!;
  icon.setAttribute("role", "button");
  icon.setAttribute("aria-label", "Help");
  icon.setAttribute("aria-describedby", "form-tip");
  const host = titleOf(el);
  const small = host.querySelector(":scope > small");
  // Otherwise straight after the label's text, ahead of any control it holds.
  const text = Array.from(host.childNodes).find((n) => n.nodeType === Node.TEXT_NODE && n.textContent!.trim());
  const before = small ?? text?.nextSibling ?? null;
  host.insertBefore(icon, before);
  host.insertBefore(document.createTextNode(" "), icon);
}

function show(icon: HTMLElement) {
  if (!tip) return;
  current = icon;
  tip.textContent = icon.dataset.tipText ?? "";
  tip.classList.add("visible");
  const margin = 8;
  const gap = 8;
  const a = icon.getBoundingClientRect();
  const t = tip.getBoundingClientRect();
  let left = a.left + a.width / 2 - t.width / 2;
  left = Math.min(Math.max(left, margin), window.innerWidth - margin - t.width);
  const below = a.bottom + gap + t.height <= window.innerHeight - margin;
  const top = below ? a.bottom + gap : Math.max(margin, a.top - gap - t.height);
  tip.style.left = `${left}px`;
  tip.style.top = `${top}px`;
  tip.classList.toggle("above", !below);
  tip.style.setProperty("--arrow", `${Math.min(Math.max(a.left + a.width / 2 - left - 5, 10), t.width - 20)}px`);
}

function hide() {
  current = null;
  tip?.classList.remove("visible");
}

/** Add "?" icons to every [data-tip] under root. Call again for content added later. */
export function addTips(root: ParentNode = document) {
  for (const el of root.querySelectorAll<HTMLElement>("[data-tip]")) addIcon(el);
}

/** Call once at start-up. */
export function initTips() {
  tip = document.createElement("div");
  tip.id = "form-tip";
  tip.className = "form-tip";
  tip.setAttribute("role", "tooltip");
  document.body.append(tip);
  addTips();

  const iconOf = (e: Event) => (e.target as HTMLElement | null)?.closest?.<HTMLElement>(".help") ?? null;
  document.addEventListener("pointerover", (e) => {
    const icon = iconOf(e);
    if (icon && icon !== current) show(icon);
  });
  document.addEventListener("pointerout", (e) => {
    const icon = iconOf(e);
    if (icon && icon !== document.activeElement && !icon.contains((e as PointerEvent).relatedTarget as Node | null)) hide();
  });
  document.addEventListener("focusin", (e) => {
    const icon = iconOf(e);
    if (icon) show(icon);
  });
  document.addEventListener("focusout", (e) => {
    if (iconOf(e)) hide();
  });
  // The "?" sits inside <label>s: a click must not open a file dialog or flip a checkbox.
  document.addEventListener("click", (e) => {
    const icon = iconOf(e);
    if (icon) {
      e.preventDefault();
      icon.focus();
      show(icon);
    }
  });
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && current) hide();
  });
  window.addEventListener("scroll", hide, { passive: true, capture: true });
  window.addEventListener("resize", hide);
}
