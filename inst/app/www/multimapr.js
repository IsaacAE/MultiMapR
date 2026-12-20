/* MultiMapR GUI -- light client-side helpers (no framework).
   - <input type="color"> Shiny binding
   - live language switch (texts come from the R dictionary)
   - light / dark theme switch
   - character list: client-side search + click-to-toggle
   - click-to-sort statistics table
*/
(function () {
  'use strict';

  var MM = window.MultiMapR = window.MultiMapR || {};
  MM.dict = null;
  MM.lang = document.documentElement.getAttribute('lang') || 'en';

  /* ---- Color input binding ------------------------------------------------ */
  var colorBinding = new Shiny.InputBinding();
  $.extend(colorBinding, {
    find: function (scope) { return $(scope).find('input.mm-color'); },
    getValue: function (el) { return el.value; },
    setValue: function (el, v) { el.value = v; },
    subscribe: function (el, cb) {
      $(el).on('input.mmColor change.mmColor', function () { MM.syncHex(el); cb(true); });
    },
    unsubscribe: function (el) { $(el).off('.mmColor'); },
    receiveMessage: function (el, data) {
      if (data.value) { el.value = data.value; MM.syncHex(el); $(el).trigger('change'); }
    },
    getRatePolicy: function () { return { policy: 'debounce', delay: 400 }; }
  });
  Shiny.inputBindings.register(colorBinding, 'multimapr.color');

  MM.syncHex = function (el) {
    var target = el.getAttribute('data-hex-target');
    if (target) { var t = document.getElementById(target); if (t) t.textContent = el.value.toUpperCase(); }
  };

  /* ---- i18n ------------------------------------------------------------------ */
  MM.t = function (key) {
    if (!MM.dict || !MM.dict[key]) return null;
    return MM.dict[key][MM.lang] || MM.dict[key].en || null;
  };
  MM.applyLang = function (root) {
    if (!MM.dict) return;
    root = root || document;
    $(root).find('[data-i18n]').each(function () {
      var v = MM.t(this.getAttribute('data-i18n')); if (v !== null) this.textContent = v;
    });
    $(root).find('[data-i18n-ph]').each(function () {
      var v = MM.t(this.getAttribute('data-i18n-ph')); if (v !== null) this.setAttribute('placeholder', v);
    });
    $(root).find('[data-i18n-title]').each(function () {
      var v = MM.t(this.getAttribute('data-i18n-title'));
      if (v !== null) { this.setAttribute('title', v); this.setAttribute('aria-label', v); }
    });
    document.documentElement.setAttribute('lang', MM.lang);
    $('.mm-lang button').each(function () {
      var on = this.getAttribute('data-lang') === MM.lang;
      this.classList.toggle('is-active', on);
      this.setAttribute('aria-pressed', on ? 'true' : 'false');
    });
    MM.syncThemeLabel();
  };
  MM.setLang = function (lang) {
    MM.lang = lang;
    try { localStorage.setItem('mm-lang', lang); } catch (e) {}
    MM.applyLang(document);
    Shiny.setInputValue('mmr_lang', lang);
  };
  Shiny.addCustomMessageHandler('mm-dict', function (msg) {
    MM.dict = msg.dict;
    MM.lang = msg.lang;
    MM.applyLang(document);
    Shiny.setInputValue('mmr_lang', MM.lang);
  });
  // Server-rendered fragments already come translated; static pieces inside them
  // (and shiny-bound placeholders) are refreshed here.
  $(document).on('shiny:value', function (e) {
    setTimeout(function () { MM.applyLang(e.target); }, 0);
  });

  /* ---- Theme ------------------------------------------------------------------ */
  MM.syncThemeLabel = function () {
    var dark = document.documentElement.getAttribute('data-bs-theme') === 'dark';
    $('.mm-theme-btn .mm-theme-label').each(function () {
      var key = dark ? 'theme_dark' : 'theme_light';
      this.setAttribute('data-i18n', key);
      var v = MM.t(key); if (v !== null) this.textContent = v;
    });
    $('.mm-theme-btn').attr('aria-pressed', dark ? 'true' : 'false');
  };
  MM.setTheme = function (theme) {
    document.documentElement.setAttribute('data-bs-theme', theme);
    try { localStorage.setItem('mm-theme', theme); } catch (e) {}
    MM.syncThemeLabel();
    if (MM.ovDraw) setTimeout(MM.ovDraw, 0);
  };
  try {
    var saved = localStorage.getItem('mm-theme');
    if (saved === 'dark' || saved === 'light') document.documentElement.setAttribute('data-bs-theme', saved);
  } catch (e) {}

  $(document).on('click', '.mm-lang button', function () { MM.setLang(this.getAttribute('data-lang')); });
  $(document).on('click', '.mm-theme-btn', function () {
    var dark = document.documentElement.getAttribute('data-bs-theme') === 'dark';
    MM.setTheme(dark ? 'light' : 'dark');
  });

  /* ---- Character list ------------------------------------------------------------ */
  MM.selectedChars = [];
  MM.markSelected = function () {
    var sel = MM.selectedChars;
    $('.mm-charrow').each(function () {
      var on = sel.indexOf(this.getAttribute('data-char')) >= 0;
      this.classList.toggle('is-selected', on);
      this.setAttribute('aria-pressed', on ? 'true' : 'false');
    });
  };
  Shiny.addCustomMessageHandler('mm-chars', function (msg) {
    MM.selectedChars = [].concat(msg.sel || []);
    MM.markSelected();
  });
  $(document).on('shiny:value', function (e) {
    if (e.name === 'char_list') setTimeout(function () { MM.markSelected(); MM.filterChars(); }, 0);
  });
  $(document).on('click', '.mm-charrow, .mm-chip-x', function () {
    Shiny.setInputValue('char_toggle', this.getAttribute('data-char'), { priority: 'event' });
  });
  MM.filterChars = function () {
    var box = document.getElementById('char_search');
    var q = box ? box.value.trim().toLowerCase() : '';
    $('.mm-charrow').each(function () {
      var name = (this.getAttribute('data-char') || '').toLowerCase();
      this.hidden = q.length > 0 && name.indexOf(q) < 0;
    });
  };
  $(document).on('input', '#char_search', MM.filterChars);

  /* ---- Sortable statistics table ------------------------------------------------- */
  $(document).on('click', '.mm-table thead th[data-col]', function () {
    var th = this, table = th.closest('table'), tbody = table.tBodies[0];
    var col = parseInt(th.getAttribute('data-col'), 10);
    var numeric = th.getAttribute('data-type') === 'num';
    var dir = th.getAttribute('data-dir') === 'asc' ? 'desc' : 'asc';
    $(table).find('thead th').removeClass('is-sorted').removeAttr('data-dir').attr('aria-sort', 'none');
    th.classList.add('is-sorted'); th.setAttribute('data-dir', dir);
    th.setAttribute('aria-sort', dir === 'asc' ? 'ascending' : 'descending');
    $(th).find('.mm-sort').text(dir === 'asc' ? '\u25B2' : '\u25BC');
    var rows = Array.prototype.slice.call(tbody.rows);
    rows.sort(function (a, b) {
      var x = a.cells[col].getAttribute('data-v'), y = b.cells[col].getAttribute('data-v');
      var r;
      if (numeric) r = parseFloat(x) - parseFloat(y);
      else r = x.localeCompare(y, undefined, { numeric: true, sensitivity: 'base' });
      return dir === 'asc' ? r : -r;
    });
    rows.forEach(function (r) { tbody.appendChild(r); });
  });

  /* ---- Data-category colors (scored / missing / inapplicable) ------------------- */
  // Matrix cells, table bars and KPI accents read these CSS variables.
  Shiny.addCustomMessageHandler('mm-stats-colors', function (msg) {
    var st = document.documentElement.style;
    [['s', 'scored'], ['m', 'missing'], ['i', 'inapplicable']].forEach(function (p) {
      st.setProperty('--mm-c-' + p[0], msg[p[1]]);
      st.setProperty('--mm-c-' + p[0] + '-ink', msg[p[1] + '_ink']);
    });
    document.documentElement.classList.toggle('mm-no-borders', !msg.borders);
    if (MM.ovDraw) MM.ovDraw();
  });

  /* ---- Taxon x character matrix: row/column highlight + readout ----------------- */
  MM.mxCategory = { 'mm-c-s': 'col_scored', 'mm-c-m': 'col_missing', 'mm-c-i': 'col_inapp' };
  MM.mxClear = function (table) {
    $(table).find('.is-hl, .is-hl-cell').removeClass('is-hl is-hl-cell');
  };
  $(document).on('mouseover', '.mm-matrix td', function () {
    var td = this, row = td.parentNode, table = td.closest('table');
    var ci = td.cellIndex;
    MM.mxClear(table);
    row.classList.add('is-hl');
    var head = table.tHead.rows[0].cells[ci];
    head.classList.add('is-hl');
    Array.prototype.forEach.call(table.tBodies[0].rows, function (r) {
      if (r.cells[ci]) r.cells[ci].classList.add('is-hl');
    });
    td.classList.add('is-hl-cell');
    var info = document.getElementById('mx_info');
    if (info) {
      var cat = MM.t(MM.mxCategory[td.className.split(' ')[0]]) || '';
      info.textContent = row.cells[0].textContent + '  ·  ' + head.textContent +
        '  =  ' + td.textContent + (cat ? '   (' + cat + ')' : '');
    }
  });
  $(document).on('mouseleave', '.mm-matrix', function () { MM.mxClear(this); });

  /* ---- Matrix: pick a color for each state of a character ------------------------ */
  // Header click opens the picker (server-side modal); moving a picker recolors the
  // column right away and reports the choice so a re-render keeps it.
  MM.mxInk = function (hex) {
    var c = [1, 3, 5].map(function (i) {
      var v = parseInt(hex.substr(i, 2), 16) / 255;
      return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4);
    });
    return (0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]) > 0.179 ? '#000000' : '#FFFFFF';
  };
  MM.mxColumn = function (ch) {
    var table = document.querySelector('.mm-matrix');
    if (!table) return null;
    var heads = table.tHead.rows[0].cells;
    for (var i = 0; i < heads.length; i++)
      if (heads[i].getAttribute('data-char') === ch) return { table: table, idx: i };
    return null;
  };
  // A column with polymorphisms keeps its state colors (data-cmap, defaults in
  // data-cmap0) and repaints every cell: plain cells in their state color, divided
  // cells (data-parts) cut into equal parts, one per state.
  MM.mxMean = function (cols) {
    var s = [0, 0, 0];
    cols.forEach(function (c) { for (var i = 0; i < 3; i++) s[i] += parseInt(c.substr(1 + 2 * i, 2), 16); });
    return '#' + s.map(function (v) {
      var h = Math.round(v / cols.length).toString(16); return h.length < 2 ? '0' + h : h;
    }).join('');
  };
  MM.mxGradient = function (cols) {
    if (cols.length === 1) return cols[0];
    var n = cols.length;
    return 'linear-gradient(90deg, ' + cols.map(function (c, k) {
      return c + ' ' + (100 * k / n) + '%, ' + c + ' ' + (100 * (k + 1) / n) + '%';
    }).join(', ') + ')';
  };
  MM.mxFill = function (td, cmap) {
    if (!td) return;
    var parts = td.getAttribute('data-parts');
    var cols = (parts ? parts.split('|') : [td.textContent]).map(function (s) { return cmap[s]; });
    if (cols.some(function (c) { return !c; })) { td.style.background = ''; td.style.color = ''; return; }
    td.style.background = MM.mxGradient(cols);
    td.style.color = MM.mxInk(MM.mxMean(cols));
  };
  MM.mxPaint = function (ch, state, color) {      // color = null clears the state
    var col = MM.mxColumn(ch); if (!col) return;
    var th = col.table.tHead.rows[0].cells[col.idx];
    if (th.hasAttribute('data-cmap')) {
      if (!th._cmap) {
        th._cmap  = JSON.parse(th.getAttribute('data-cmap'));
        th._cmap0 = JSON.parse(th.getAttribute('data-cmap0') || '{}');
      }
      if (state === null) th._cmap = JSON.parse(JSON.stringify(th._cmap0));
      else if (color === null) { if (th._cmap0[state]) th._cmap[state] = th._cmap0[state]; else delete th._cmap[state]; }
      else th._cmap[state] = color;
      Array.prototype.forEach.call(col.table.tBodies[0].rows, function (r) { MM.mxFill(r.cells[col.idx], th._cmap); });
      return;
    }
    Array.prototype.forEach.call(col.table.tBodies[0].rows, function (r) {
      var td = r.cells[col.idx];
      if (!td || (state !== null && td.textContent !== state)) return;
      td.style.background = color || '';
      td.style.color = color ? MM.mxInk(color) : '';
    });
  };
  $(document).on('click', '.mm-matrix thead th.mm-mx-colhead', function () {
    Shiny.setInputValue('mx_char_click', this.getAttribute('data-char'), { priority: 'event' });
  });
  $(document).on('input', 'input.mm-mx-pick', function () {
    var ch = this.getAttribute('data-char'), st = this.getAttribute('data-state');
    MM.mxPaint(ch, st, this.value);
    Shiny.setInputValue('mx_color_set', { char: ch, state: st, color: this.value },
                        { priority: 'event' });
  });
  Shiny.addCustomMessageHandler('mm-mx-colors', function (msg) {
    if (msg.reset) MM.mxPaint(msg.char, null, null);
  });

  /* ---- Matrix overview (bird's-eye view) ------------------------------------------- */
  // The whole taxon x character matrix on a canvas, one small cell each, with a strip of
  // parsimony classes above the columns. Data arrive in the 'mm-overview' message; the
  // cell colors are the data-category colors (CSS variables), so they follow the pickers.
  MM.ov = { data: null, geo: null };
  MM.ovCss = function (name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); };
  MM.ovT = function (key, fallback) { var v = MM.t(key); return v === null ? fallback : v; };
  MM.ovClassColor = function (cls) {
    var v = { informative: '--mm-ok', constant: '--mm-ink3', autapomorphic: '--mm-err' }[cls] || '--mm-border2';
    return MM.ovCss(v);
  };
  MM.ovLegend = function () {
    var box = document.getElementById('ov_legend'); if (!box) return;
    var items = [
      ['col_scored', 'Coded', 'var(--mm-c-s)'], ['col_missing', 'Missing (?)', 'var(--mm-c-m)'],
      ['col_inapp', 'Inapplicable (-)', 'var(--mm-c-i)'], ['ov_poly', 'polymorphic', 'var(--mm-c-s)', true]];
    var classes = [['info_informative', 'informative', 'var(--mm-ok)'], ['info_constant', 'constant', 'var(--mm-ink3)'],
                   ['info_autapomorphic', 'autapomorphic', 'var(--mm-err)'], ['info_no_data', 'no data', 'var(--mm-border2)']];
    function sw(it) {
      return '<span class="mm-ov-sw"><i style="background:' + it[2] + '">' + (it[3] ? '<u></u>' : '') + '</i><span data-i18n="' +
             it[0] + '">' + MM.ovT(it[0], it[1]) + '</span></span>';
    }
    box.innerHTML = items.map(sw).join('') + '<span class="mm-ov-sw"><b data-i18n="ov_class">' +
      MM.ovT('ov_class', 'Character class') + '</b></span>' + classes.map(sw).join('');
  };
  MM.ovBuild = function () {
    var d = MM.ov.data;
    if (d && d.rows) d.mat = d.rows.map(function (r) { return r.split('\t'); });
    MM.ovLegend();
    MM.ovDraw();
  };
  MM.ovGeometry = function (ctx) {
    var d = MM.ov.data, wrap = document.getElementById('ov_wrap');
    var nT = d.species.length, nC = d.chars.length;
    var sel = parseInt(document.getElementById('ov_size').value, 10) || 0;
    var avail = Math.max(120, wrap.clientWidth - 18);
    ctx.font = '10px sans-serif';
    var maxName = d.species.reduce(function (m, s) { return Math.max(m, ctx.measureText(s).width); }, 0);
    function chOf(cw) { return Math.max(8, Math.min(22, Math.round(cw * 1.6))); }
    var cw = sel || Math.min(16, Math.max(3, Math.floor(avail / nC)));
    var ch = chOf(cw), names = ch >= 10, gutter = names ? Math.ceil(maxName) + 10 : 0;
    if (!sel && names) {
      cw = Math.min(16, Math.max(3, Math.floor((avail - gutter) / nC)));
      ch = chOf(cw); names = ch >= 10; if (!names) gutter = 0;
    }
    var ruler = 14, strip = 10, gap = 3;
    return { nT: nT, nC: nC, cw: cw, ch: ch, names: names, gutter: gutter, ruler: ruler, strip: strip,
             top: ruler + strip + gap, W: gutter + nC * cw, H: ruler + strip + gap + nT * ch };
  };
  MM.ovDraw = function () {
    var d = MM.ov.data, cv = document.getElementById('ov_canvas'), hv = document.getElementById('ov_hover');
    if (!cv || !hv) return;
    var wrap = document.getElementById('ov_wrap');
    if (!d || d.empty || !d.rows || wrap.clientWidth === 0) return;     // hidden tab: drawn when shown
    var dpr = window.devicePixelRatio || 1, ctx = cv.getContext('2d');
    var g = MM.ov.geo = MM.ovGeometry(ctx);
    [cv, hv].forEach(function (c) {
      c.width = Math.round(g.W * dpr); c.height = Math.round(g.H * dpr);
      c.style.width = g.W + 'px'; c.style.height = g.H + 'px';
    });
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, g.W, g.H);
    var dim = document.getElementById('ov_dim').checked;
    var col = { s: MM.ovCss('--mm-c-s'), m: MM.ovCss('--mm-c-m'), i: MM.ovCss('--mm-c-i') };
    var ink = MM.ovCss('--mm-ink2'), line = MM.ovCss('--mm-border2');
    var pad = g.cw >= 5 ? 1 : 0, padY = g.ch >= 8 ? 1 : 0;
    // ruler
    ctx.fillStyle = ink; ctx.strokeStyle = ink; ctx.font = '9px sans-serif'; ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
    var step = [5, 10, 20, 50, 100, 200, 500, 1000].filter(function (k) { return k * g.cw >= 34; })[0] || 1000;
    for (var k = step; k <= g.nC; k += step) {
      var x = g.gutter + (k - 0.5) * g.cw;
      ctx.fillText(String(k), x, g.ruler - 5);
      ctx.beginPath(); ctx.moveTo(x, g.ruler - 3); ctx.lineTo(x, g.ruler); ctx.stroke();
    }
    // class strip
    for (var j = 0; j < g.nC; j++) {
      ctx.fillStyle = MM.ovClassColor(d.classes[j]);
      ctx.fillRect(g.gutter + j * g.cw, g.ruler, g.cw - pad, g.strip);
    }
    // cells
    for (var j2 = 0; j2 < g.nC; j2++) {
      ctx.globalAlpha = (dim && d.classes[j2] !== 'informative') ? 0.28 : 1;
      for (var i = 0; i < g.nT; i++) {
        var v = d.mat[i][j2], cat = v === '?' ? 'm' : (v === '-' ? 'i' : 's');
        var x0 = g.gutter + j2 * g.cw, y0 = g.top + i * g.ch;
        ctx.fillStyle = col[cat];
        ctx.fillRect(x0, y0, g.cw - pad, g.ch - padY);
        if (v.indexOf('/') >= 0) {                      // polymorphism: dark mark in the middle
          var s = Math.max(2, Math.floor(Math.min(g.cw, g.ch) / 2.5));
          ctx.fillStyle = 'rgba(0,0,0,0.6)';
          ctx.fillRect(x0 + (g.cw - pad - s) / 2, y0 + (g.ch - padY - s) / 2, s, s);
        }
      }
    }
    ctx.globalAlpha = 1;
    // guides every 10 characters and every 5 taxa
    ctx.strokeStyle = line; ctx.lineWidth = 1;
    ctx.beginPath();
    for (var gx = 10; gx < g.nC; gx += 10) { var xx = g.gutter + gx * g.cw - 0.5; ctx.moveTo(xx, g.top); ctx.lineTo(xx, g.H); }
    for (var gy = 5; gy < g.nT; gy += 5) { var yy = g.top + gy * g.ch - 0.5; ctx.moveTo(g.gutter, yy); ctx.lineTo(g.W, yy); }
    ctx.stroke();
    // taxon names when the rows are tall enough
    if (g.names) {
      ctx.fillStyle = MM.ovCss('--mm-ink'); ctx.font = 'italic 10px sans-serif'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      d.species.forEach(function (s, i) { ctx.fillText(s, g.gutter - 6, g.top + i * g.ch + g.ch / 2); });
    }
  };
  MM.ovPick = function (e) {
    var g = MM.ov.geo, d = MM.ov.data; if (!g || !d || !d.mat) return null;
    var r = document.getElementById('ov_canvas').getBoundingClientRect();
    var j = Math.floor((e.clientX - r.left - g.gutter) / g.cw), i = Math.floor((e.clientY - r.top - g.top) / g.ch);
    var inStrip = e.clientY - r.top >= g.ruler && e.clientY - r.top < g.ruler + g.strip;
    if (j < 0 || j >= g.nC) return null;
    if (inStrip) return { j: j, i: -1 };
    return (i < 0 || i >= g.nT) ? null : { j: j, i: i };
  };
  MM.ovHover = function (e) {
    var p = MM.ovPick(e), g = MM.ov.geo, hv = document.getElementById('ov_hover'), info = document.getElementById('ov_info');
    var hx = hv.getContext('2d'), dpr = window.devicePixelRatio || 1;
    hx.setTransform(dpr, 0, 0, dpr, 0, 0); hx.clearRect(0, 0, g.W, g.H);
    if (!p) { info.textContent = MM.ovT('ov_hint', ''); return; }
    var d = MM.ov.data, cls = d.classes[p.j];
    hx.strokeStyle = MM.ovCss('--mm-ink'); hx.lineWidth = 1.5;
    hx.strokeRect(g.gutter + p.j * g.cw - 0.5, g.ruler - 0.5, g.cw + 1, g.H - g.ruler + 1);
    var clsTxt = MM.ovT('info_' + cls, cls);
    if (p.i < 0) {
      info.textContent = d.chars[p.j] + '  ·  ' + MM.ovT('ov_class', 'Character class') + ': ' + clsTxt;
    } else {
      hx.strokeRect(g.gutter - 0.5, g.top + p.i * g.ch - 0.5, g.W - g.gutter + 1, g.ch + 1);
      var v = d.mat[p.i][p.j];
      var cat = v === '?' ? MM.ovT('col_missing', 'Missing (?)') : (v === '-' ? MM.ovT('col_inapp', 'Inapplicable (-)') :
                (v.indexOf('/') >= 0 ? MM.ovT('ov_poly', 'polymorphic') : MM.ovT('col_scored', 'Coded')));
      info.textContent = d.species[p.i] + '  ·  ' + d.chars[p.j] + '  =  ' + v + '   (' + cat + ')   ·   ' + clsTxt;
    }
  };
  MM.ovJump = function (j) {
    var name = MM.ov.data.chars[j];
    var link = document.querySelector('.mm-tabcard .nav-link[data-value="matrix"]');
    if (link) link.click();
    setTimeout(function () {
      var th = Array.prototype.filter.call(document.querySelectorAll('.mm-matrix thead th.mm-mx-colhead'),
                 function (t) { return t.getAttribute('data-char') === name; })[0];
      var info = document.getElementById('mx_info');
      if (!th) { if (info) info.textContent = MM.ovT('ov_no_matrix', ''); return; }
      th.scrollIntoView({ block: 'nearest', inline: 'center' });
      th.classList.add('mm-ov-flash');
      setTimeout(function () { th.classList.remove('mm-ov-flash'); }, 1800);
    }, 250);
  };
  Shiny.addCustomMessageHandler('mm-overview', function (msg) { MM.ov.data = msg; MM.ovBuild(); });
  $(document).on('mousemove', '#ov_canvas', function (e) { if (MM.ov.geo) MM.ovHover(e.originalEvent); });
  $(document).on('mouseleave', '#ov_canvas', function () {
    var g = MM.ov.geo; if (!g) return;
    var hv = document.getElementById('ov_hover'), dpr = window.devicePixelRatio || 1;
    hv.getContext('2d').setTransform(dpr, 0, 0, dpr, 0, 0); hv.getContext('2d').clearRect(0, 0, g.W, g.H);
    document.getElementById('ov_info').textContent = MM.ovT('ov_hint', '');
  });
  $(document).on('click', '#ov_canvas', function (e) {
    var p = MM.ovPick(e.originalEvent); if (p) MM.ovJump(p.j);
  });
  $(document).on('change', '#ov_dim, #ov_size', function () { MM.ovDraw(); });
  $(document).on('shown.bs.tab', function (e) {
    if (e.target && e.target.getAttribute('data-value') === 'overview') MM.ovDraw();
  });
  var ovTimer = null;
  window.addEventListener('resize', function () { clearTimeout(ovTimer); ovTimer = setTimeout(MM.ovDraw, 150); });

  /* ---- Preview canvas height ---------------------------------------------------- */
  MM.setCanvasHeight = function (h) {
    var c = document.getElementById('mm-canvas'); if (c && h) c.style.height = h + 'px';
  };
  $(document).on('shiny:inputchanged', function (e) {
    if (e.name === 'preview_height') MM.setCanvasHeight(e.value);
  });

  /* ---- Misc server messages -------------------------------------------------------- */
  // Shows the source of preloaded data inside a fileInput's text box
  Shiny.addCustomMessageHandler('mm-file-label', function (msg) {
    var el = document.getElementById(msg.id);
    if (!el) return;
    var box = $(el).closest('.input-group').find('input[type=text]');
    box.val(msg.text || '');
    if (!msg.text) {
      $(el).val('');
      $(el).closest('.shiny-input-container').find('.progress').css('visibility', 'hidden');
    }
  });

  Shiny.addCustomMessageHandler('mm-class', function (msg) {
    var el = document.getElementById(msg.id);
    if (el) { el.classList.toggle(msg.cls, !!msg.on); el.setAttribute('aria-pressed', msg.on ? 'true' : 'false'); }
  });

  // Logs stay scrolled to the newest line
  $(document).on('shiny:value', function (e) {
    var el = e.target;
    if (el && el.classList && el.classList.contains('mm-log')) {
      setTimeout(function () { el.scrollTop = el.scrollHeight; }, 0);
    }
  });

  $(document).on('shiny:connected', function () {
    $('input.mm-color').each(function () { MM.syncHex(this); });
    MM.syncThemeLabel();
  });
})();
