/* Accessible UI primitives following modern-web-guidance:
   - dark-mode-toggle (meta color-scheme + localStorage + storage sync + system reversion)
   - light-dismiss-a-dialog (closedby="any" + Safari bounding-box fallback)
   - sortable-table (Intl.Collator, data-value, moveBefore fallback, aria-sort on active th only, role="status")
   - tabs (focusgroup="tablist nomemory" + lazy @microsoft/focusgroup-polyfill + beforematch)
*/

export function initColorSchemeToggle(btn: HTMLButtonElement): void {
  const meta = document.querySelector<HTMLMetaElement>('meta[name="color-scheme"]');
  if (!meta) return;

  const getSystemScheme = (): 'light' | 'dark' =>
    window.matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light';

  const getStored = (): 'light' | 'dark' | null => {
    try {
      const v = localStorage.getItem('color-scheme');
      return v === 'light' || v === 'dark' ? v : null;
    } catch {
      return null;
    }
  };

  const applyMeta = (stored: 'light' | 'dark' | null) => {
    meta.content = stored ?? 'light dark';
  };

  applyMeta(getStored());

  btn.addEventListener('click', () => {
    const sys = getSystemScheme();
    const currentRendered = getStored() ?? sys;
    const target: 'light' | 'dark' = currentRendered === 'dark' ? 'light' : 'dark';
    if (target === sys) {
      try {
        localStorage.removeItem('color-scheme');
      } catch {}
      applyMeta(null);
    } else {
      try {
        localStorage.setItem('color-scheme', target);
      } catch {}
      applyMeta(target);
    }
  });

  window.addEventListener('storage', (e) => {
    if (e.key === 'color-scheme') {
      applyMeta(getStored());
    }
  });
}

export function initDetailDialog(dialog: HTMLDialogElement): {
  open: (eyebrow: string, title: string, html: string) => void;
} {
  // Mandatory fallback for browsers without native <dialog closedby="any"> support (e.g., Safari)
  if (!('closedBy' in HTMLDialogElement.prototype)) {
    dialog.addEventListener('click', (event) => {
      if (event.target !== dialog) return;
      const rect = dialog.getBoundingClientRect();
      const inside =
        rect.top <= event.clientY &&
        event.clientY <= rect.top + rect.height &&
        rect.left <= event.clientX &&
        event.clientX <= rect.left + rect.width;
      if (!inside) dialog.close();
    });
  }

  return {
    open(eyebrow: string, title: string, html: string) {
      const eb = dialog.querySelector('#dialogEyebrow');
      const ti = dialog.querySelector('#dialogTitle');
      const bd = dialog.querySelector('#dialogBody');
      if (eb) eb.textContent = eyebrow;
      if (ti) ti.textContent = title;
      if (bd) bd.innerHTML = html;
      if (!dialog.open) dialog.showModal();
    },
  };
}

const collator = new Intl.Collator(undefined, { numeric: true, sensitivity: 'base' });

export function enhanceSortableTable(table: HTMLTableElement): void {
  const tbody = table.tBodies[0];
  const thead = table.tHead;
  if (!tbody || !thead) return;
  const statusEl = document.getElementById('sortStatusRegion');

  const performSort = (btn: HTMLButtonElement) => {
    const th = btn.closest('th');
    if (!th) return;
    const direction = th.getAttribute('aria-sort') === 'ascending' ? 'descending' : 'ascending';
    for (const cell of Array.from(thead.rows[0].cells)) {
      cell.removeAttribute('aria-sort');
    }
    th.setAttribute('aria-sort', direction);

    const colIdx = th.cellIndex;
    const dataType = th.dataset.type || 'string';
    const factor = direction === 'ascending' ? 1 : -1;

    const rows = Array.from(tbody.rows);
    const keyed = rows.map((row) => {
      const cell = row.cells[colIdx];
      const raw = cell?.dataset.value ?? cell?.textContent?.trim() ?? '';
      return { row, raw };
    });

    keyed.sort((a, b) => {
      if (dataType === 'number') {
        const na = a.raw === '' || a.raw === 'NA' ? Number.NEGATIVE_INFINITY : Number(a.raw);
        const nb = b.raw === '' || b.raw === 'NA' ? Number.NEGATIVE_INFINITY : Number(b.raw);
        if (na === nb) return 0;
        return factor * (na - nb);
      }
      return factor * collator.compare(a.raw, b.raw);
    });

    const moveFn = typeof (tbody as any).moveBefore === 'function'
      ? (row: HTMLTableRowElement) => (tbody as any).moveBefore(row, null)
      : (row: HTMLTableRowElement) => tbody.appendChild(row);

    for (const item of keyed) {
      moveFn(item.row);
    }

    if (statusEl) {
      statusEl.textContent = `Sorted by ${btn.textContent?.trim() ?? 'column'}, ${direction}, ${rows.length} rows`;
    }
  };

  // Support native Invoker Commands (--sort) AND click fallback for browsers without invoker commands
  table.addEventListener('command', (ev: Event) => {
    const ce = ev as Event & { command?: string; source?: HTMLElement };
    if (ce.command === '--sort' && ce.source instanceof HTMLButtonElement) {
      performSort(ce.source);
    }
  });

  thead.addEventListener('click', (ev) => {
    const btn = (ev.target as HTMLElement | null)?.closest<HTMLButtonElement>('button[data-sort-btn]');
    if (!btn) return;
    if ('commandForElement' in HTMLButtonElement.prototype && btn.hasAttribute('commandfor')) return;
    performSort(btn);
  });
}

let focusgroupLoaded = false;

export async function enhanceSubTabs(root: HTMLElement): Promise<void> {
  const tablists = Array.from(root.querySelectorAll<HTMLElement>('[data-subtabs]'));
  if (!tablists.length) return;

  if (!focusgroupLoaded && !Object.hasOwn(HTMLElement.prototype, 'focusGroup')) {
    focusgroupLoaded = true;
    try {
      const mod = await import('@microsoft/focusgroup-polyfill');
      if (typeof (mod as any).polyfill === 'function') {
        (mod as any).polyfill();
      }
    } catch {
      // Graceful fallback: manual ArrowLeft/ArrowRight roving focus below
    }
  }

  for (const wrapper of tablists) {
    const list = wrapper.querySelector<HTMLElement>('[focusgroup]');
    const tabs = Array.from(wrapper.querySelectorAll<HTMLButtonElement>('[role="tab"]'));
    const panels = Array.from(wrapper.querySelectorAll<HTMLElement>('[role="tabpanel"]'));
    if (!list || !tabs.length) continue;

    const selectTab = (targetTab: HTMLButtonElement) => {
      const panelId = targetTab.dataset.panel;
      for (const t of tabs) {
        const active = t === targetTab;
        t.setAttribute('aria-selected', active ? 'true' : 'false');
        t.toggleAttribute('focusgroupstart', active);
        t.tabIndex = active ? 0 : -1;
      }
      for (const p of panels) {
        const show = p.id === panelId;
        if (show) {
          p.removeAttribute('hidden');
          p.tabIndex = 0;
        } else {
          p.setAttribute('hidden', 'until-found');
          p.removeAttribute('tabindex');
        }
      }
      targetTab.scrollIntoView({ block: 'nearest', inline: 'nearest' });
    };

    for (const tab of tabs) {
      tab.addEventListener('click', () => selectTab(tab));
      tab.addEventListener('keydown', (e) => {
        const idx = tabs.indexOf(tab);
        if (e.key === 'ArrowRight') {
          e.preventDefault();
          const next = tabs[(idx + 1) % tabs.length];
          next.focus();
          selectTab(next);
        } else if (e.key === 'ArrowLeft') {
          e.preventDefault();
          const prev = tabs[(idx - 1 + tabs.length) % tabs.length];
          prev.focus();
          selectTab(prev);
        }
      });
    }

    for (const p of panels) {
      p.addEventListener('beforematch', () => {
        const matchTab = tabs.find((t) => t.dataset.panel === p.id);
        if (matchTab) selectTab(matchTab);
      });
    }
  }
}

export function escHtml(s: unknown): string {
  return String(s ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

export function downloadCsv(filename: string, headers: string[], rows: (string | number | null | undefined)[][]): void {
  const esc = (v: string | number | null | undefined) => {
    const s = v === null || v === undefined ? '' : String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const csv = [headers.map(esc).join(','), ...rows.map((r) => r.map(esc).join(','))].join('\n');
  const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}
