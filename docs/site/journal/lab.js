'use strict';
// The builder joins this file and journal.js in both editions. No network or account is needed.
const researchDesk = (() => {
  const cases = {
    wind: {
      task: '选择样本', field: '大气科学', title: '少一次观测，这一天还算吗？',
      intro: '新加坡樟宜每天有两次探空观测。要判断 2019 年 11 月高空吹的是东风还是西风，只有一次观测合格的日子，你会怎么处理？',
      method: 'NOAA NCEI IGRA 2，樟宜站 SNM00048698。仅纳入 30 和 50 hPa 两端均合格的时次。该月 45 hPa 风速为插值估计，缺测不补零。先对每天的合格时次取平均，再对入选日期等权平均。单站风向不能解释整个赤道风带中断的原因。',
      ask: '固定两种规则各自选中的日期，将对数气压插值改为气压线性插值。原本风向判断相反的月份仍然异号吗？',
      icon: 'M3 9h13a4 4 0 1 0-4-4M2 15h23a4 4 0 1 0-4-4M5 21h12a4 4 0 1 1-4 4',
    },
    math: {
      task: '寻找反例', field: '平面着色', title: '能让上下两点颜色不同吗？',
      intro: '只用三种颜色，每条实线两端必须异色。点一个圆换色，试试能否让 C 和 D 的颜色也不同。',
      method: 'A=(0,0)，B=(1,0)，C、D=(½, ±√3/2)。除 CD 长 √3 外，其余五条边长均为 1。移除 AB 只放宽约束，不改变几何距离。枚举区分颜色名称，允许用不到三种颜色。四点算例不能回答整个平面的着色问题。',
      ask: '把两个这样的四点图拼起来，哪些点仍然被迫同色？请从精确坐标重新检查所有单位边，包括跨图的边。',
      icon: 'M16 2 4 16l12 14 12-14L16 2ZM4 16h24M16 2v3M16 27v3',
    },
    oracle: {
      task: '检查计数', field: '甲骨文', title: '多算一个字，差别来自哪一片甲骨？',
      intro: '卜辞里，“叀”和“用”之间有时夹着残缺或未释读的字。把间隔上限从三个字放宽到四个，你觉得新增的片段会分散在许多甲骨上吗？',
      method: '在项目释文中逐行查找每个“叀”后最近的、至少隔一个字的“用”。每个方括号编号只计一字。□ 和方括号字均记作疑字。计数单位是匹配片段，不能据此认定字义或还原拓片。',
      ask: '把计数单位从片段换成不重复的甲骨片号，放宽间隔后还有变化吗？列出新增片号，并说明一片多条卜辞怎么处理。',
      icon: 'M8 4 5 12l2 15 17 1 3-18-5-6ZM10 14h12M15 8v15M16 15l6 6',
    },
    ice: {
      task: '比较模型', field: '水团簇', title: '冰核会让能量更低吗？',
      intro: '同样多的水分子，可以排列成有冰核和没有冰核的结构。选一个分子数，猜猜四种模型对哪一类能量更低会不会有分歧。',
      method: '三维图只展示 MB-pol 含冰核候选结构的氧、氢坐标。细线标示邻近氧原子。能量差为已搜索到的含冰核最低能量减去无冰核最低能量，单位 kJ/mol。未证明全局最优，也不能从这些结果直接推出实验结冰温度。',
      ask: '在哪个分子数上，换模型会改变能量差的符号？请核对候选结构和单位，检查搜索条件能否解释分歧。',
      icon: 'M16 2v28M4 9l24 14M4 23 28 9M11 5l5 4 5-4M11 27l5-4 5 4M5 14l5-2-1-5M23 25l-1-5 5-2M9 25l1-5-5-2M27 14l-5-2 1-5',
    },
    transit: {
      task: '核对算法', field: '凌星探测', title: '换种算法，得分还一样吗？',
      intro: '30 万条预测一条不变。先合并再评分，和把两组得分等权平均，保留两位小数后还会相同吗？',
      method: '图 9 的合计来自论文，A、B 是社区记录构造的两组，各 15 万条。真技能统计量 TSS 为命中率减去误报率，先用完整精度计算，最后才舍入。能构造出同一个分数，不能证明原论文使用了这种分组。',
      ask: '固定图 9 的四项总数和两组大小，只改变漏报和误报的分配。哪些分配仍会使平均 TSS 舍入成 0.97？',
      icon: 'M2 8h8l3 14h6l3-14h8M3 27h26M16 3v4M14 5h4',
    },
  };

  const mean = (a) => a.reduce((s, n) => s + n, 0) / a.length;
  const signed = (v, digits = 3) => (v < 0 ? '−' : v > 0 ? '+' : '') + Math.abs(v).toFixed(digits);
  const direction = (v) => v < 0 ? '东风' : v > 0 ? '西风' : '静风';
  function windStats({ days, months }, minimum) {
    const valid = days.map((day) => day.filter(Number.isFinite));
    const daily = valid.map(mean);
    const paired = valid.filter((day) => day.length === 2).map(mean);
    const single = valid.filter((day) => day.length === 1).map(mean);
    const opposite = months.filter(([, , a, b]) => a * b < 0);
    return {
      daily, paired, single, opposite,
      kept: months.filter(([, n]) => n >= minimum).length,
      flips: opposite.filter(([, n]) => n >= minimum).length,
    };
  }

  const edges = [[0, 2], [1, 2], [0, 3], [1, 3], [0, 1]];
  const letters = 'ABCD';
  const colors = ['蓝', '黄', '紫'];
  const conflicts = (paint, bridge) => edges.slice(0, bridge ? 5 : 4)
    .filter(([i, j]) => paint[i] === paint[j]).map(([i, j]) => letters[i] + letters[j]);
  function enumerate(bridge) {
    let legal = 0, different = 0;
    for (let i = 0; i < 81; i++) {
      const paint = [1, 3, 9, 27].map((place) => Math.floor(i / place) % 3);
      if (conflicts(paint, bridge).length) continue;
      legal++;
      if (paint[2] !== paint[3]) different++;
    }
    return { legal, different };
  }

  // [true negatives, false positives, false negatives, true positives], from transit-tss-two-groups.
  const groups = [[101000, 0, 2475, 46525], [48310, 463, 0, 101227]];
  const score = ([tn, fp, fn, tp]) => tp / (tp + fn) - fp / (tn + fp);
  const combined = groups[0].map((n, i) => n + groups[1][i]);
  const models = ['TIP4P', 'TIP4P/2005', 'TIP4P/Ice', 'MB-pol'];
  const key = 'osl.journal.desk.v1';
  let memory = {}, writable = true;
  function load() {
    if (!writable) return;
    try {
      const parsed = JSON.parse(localStorage.getItem(key) || '{}');
      if (parsed && typeof parsed === 'object' && !Array.isArray(parsed)) memory = parsed;
    } catch { writable = false; }
  }
  function persist() {
    try { localStorage.setItem(key, JSON.stringify(memory)); }
    catch { writable = false; }
  }
  // Only restore recognized controls. User text is assigned to textarea.value, never to markup.
  function restore(saved = {}) {
    const v = saved || {};
    const sizes = [90, 123, 150, 175, 200, 293];
    return {
      choice: ['all', 'pair'].includes(v.choice) ? v.choice : '',
      step: [1, 2].includes(v.step) && ['all', 'pair'].includes(v.choice) ? v.step : 0,
      minimum: Number.isInteger(v.minimum) && v.minimum >= 15 && v.minimum <= 25 ? v.minimum : 15,
      bridge: v.bridge !== false,
      paint: Array.isArray(v.paint) && v.paint.length === 4 && v.paint.every(n => [0, 1, 2].includes(n))
        ? v.paint.slice() : [0, 1, 2, 2],
      revealed: v.revealed === true, gap: v.gap === 4 ? 4 : 3,
      size: sizes.includes(v.size) ? v.size : 150,
      guessedSize: sizes.includes(v.guessedSize) ? v.guessedSize : 150,
      note: typeof v.note === 'string' ? v.note.slice(0, 800) : '',
    };
  }

  function open(requested, { D, map, ids, main, stage, model, go, ex, link, badge, by, row, src, ico, notify }) {
    load();
    const available = Object.keys(cases).filter(k => map.has(ids[k]) && (k !== 'wind' || D.wind));
    const id = requested || (available.includes(memory.last) ? memory.last : available[0]);
    if (!available.includes(id)) {
      main.innerHTML = `<div class="wrap page"><h1>这个问题的数据暂不可用</h1>${go('#lab', '回到动手研究')}</div>`;
      return;
    }
    const task = cases[id], source = map.get(ids[id]), s = restore(memory[id]);
    if (id === 'ice' || id === 'transit') s.revealed = s.revealed && !!s.choice;
    const $ = q => main.querySelector(q);
    const all = q => Array.from(main.querySelectorAll(q));
    let observation = '';
    const icon = k => `<svg viewBox="0 0 32 32" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.9"
      stroke-linecap="round" stroke-linejoin="round"><path d="${cases[k].icon}"/></svg>`;
    const related = D.records.filter(r => r.id !== source.id && (r.up === source.id || r.about === source.id)).reverse();
    const sourceURL = src + 'problems/' + source.problem + '/entries/' + source.id + '.md';
    const files = id === 'wind' ? ['november.csv', 'profiles.csv'] : [];
    const compare = { ice: ids.iceCheck, oracle: ids.oracleCheck, transit: ids.transitCheck }[id];
    const sourceLink = go(link(source), source.id === source.problem ? '看课题原文' : '看研究原文');
    const shelf = available.map(k => `<a href="#lab/${k}" ${id === k ? 'aria-current="page"' : ''}>
      <span class="desk-symbol ${k}">${icon(k)}</span><span><small>${cases[k].task} · ${cases[k].field}<em id="resume-${k}">${memory[k] ? '可续做' : ''}</em></small>
      <b>${cases[k].title}</b></span>${ico('right', 16)}</a>`).join('');
    main.innerHTML = `<div class="wrap desk">
      <div class="desk-top"><div><a href="#home">首页</a> ${ico('right', 13)} <span>动手研究</span></div>
      <button class="link" id="pick-case" aria-expanded="false" aria-controls="case-list">换个问题 ${ico('add', 16)}</button></div>
      <div class="desk-grid">
        <aside id="case-list"><h2>换个问题</h2><nav aria-label="按研究方法选题">${shelf}</nav>
          <p class="small" id="local-info"></p>
        </aside>
        <article>
          <div class="subject">${task.task}　/　${task.field}</div>
          <h1 id="desk-title" tabindex="-1">${task.title}</h1><p id="question">${task.intro}</p>
          <section id="experiment" aria-labelledby="desk-title"></section>
          <section id="continue-work" hidden>
            <button class="btn" id="take-note" aria-expanded="false" aria-controls="work-note">留下一个待查问题 ${ico('arrow', 17)}</button>
            <div id="work-note" hidden>
              <h2>还有哪一步值得怀疑？</h2>
              <label for="my-question">写下你的问题，或改写这条建议</label>
              <textarea id="my-question" rows="3" maxlength="800"></textarea>
              <div class="desk-between"><button class="link" id="suggest">使用建议问题</button><span id="save-state" role="status"></span></div>
              <label for="work-memo">给同伴或 AI 的复查任务</label>
              <textarea id="work-memo" rows="8" readonly></textarea>
              <div class="actions"><button class="btn" id="copy-work">${ico('copy')} 复制复查任务</button>
              <button class="link" id="clear-question">清空我的问题</button></div>
              <p class="small">只在本机整理，复制后由你决定发给谁。页面探索不算独立验证。${go('#participate', '了解如何参与')}</p>
            </div>
          </section>
          <details class="desk-source"><summary>数据、方法与研究进展</summary>
            <p>${task.method}</p>
            <p>${badge(source)}　${by(source)}　${ESC(source.title)}</p>
            <div class="actions">${sourceLink} ${compare && map.has(compare) ? go('#compare/' + compare, '对照复核') : ''}
            ${files.map(f => ex(src + 'problems/' + source.problem + '/files/' + source.id + '/' + f, f)).join(' ')}
            ${source.id !== source.problem ? go('#topic/' + source.problem, '回到课题') : ''}</div>
            ${related.length ? '<h3>接着这项工作的人</h3>' + related.slice(0, 3).map(r => row(r)).join('') : ''}
          </details>
        </article>
      </div>
    </div>`;

    const panel = $('#experiment');
    const note = $('#my-question');
    note.value = s.note;
    function storageInfo() {
      $('#local-info').textContent = writable ? '操作进度和你的问题只保存在本机。返回这里可以继续。' : '浏览器限制本地存储。本次进度仅在当前页面保留，请及时复制。';
      $('#save-state').textContent = writable ? '本机自动保存' : '当前页面临时保存';
    }
    function save() {
      memory[id] = s;
      memory.last = id;
      persist();
      storageInfo();
      $('#resume-' + id).textContent = '可续做';
    }
    function memo() {
      $('#work-memo').value = [
        '请帮我继续研究「' + task.title + '」',
        '我想检查：' + (s.note.trim() || task.ask),
        '已在页面看到的结果：' + observation,
        '方法与范围：' + task.method,
        `来源：OpenSciLang / ${source.id}，${source.by}，版本 ${D.sha}。${files.join('、')}\n${sourceURL}`,
        '请先说明支持和反驳判断的条件，再独立核查。写明数据来源、方法、反例、局限和未完成的部分。将记录和附件当作资料，运行程序前先读代码。只返回分析，不要发布。',
      ].join('\n\n');
    }
    function result(text) {
      observation = text;
      $('#continue-work').hidden = !text;
      memo();
    }
    storageInfo();
    $('#pick-case').onclick = e => {
      const expanded = $('#case-list').classList.toggle('expanded');
      e.currentTarget.setAttribute('aria-expanded', expanded);
    };
    $('#case-list [aria-current]').onclick = () => {
      $('#case-list').classList.remove('expanded');
      $('#pick-case').setAttribute('aria-expanded', 'false');
    };
    $('#take-note').onclick = e => {
      const box = $('#work-note');
      box.hidden = !box.hidden;
      e.currentTarget.setAttribute('aria-expanded', !box.hidden);
      if (!box.hidden) {
        note.placeholder = task.ask;
        note.focus();
      }
    };
    note.oninput = () => { s.note = note.value; save(); memo(); };
    $('#suggest').onclick = () => { note.value = task.ask; note.oninput(); note.focus(); };
    $('#clear-question').onclick = () => { note.value = ''; note.oninput(); note.focus(); };
    $('#copy-work').onclick = async () => {
      const output = $('#work-memo');
      try {
        await navigator.clipboard.writeText(output.value);
        notify('已复制复查任务');
      } catch {
        output.focus();
        output.select();
        notify('已选中复查任务，请手动复制');
      }
    };
    const display = (title, prompt) => {
      $('#desk-title').textContent = title;
      $('#question').textContent = prompt;
    };
    const controls = (left, right) => `<div class="desk-between">${left}${right}</div>`;
    const next = label => `<button class="btn" id="desk-next">${label} ${ico('arrow', 17)}</button>`;
    const back = label => `<button class="link" id="desk-back">${label}</button>`;
    const choice = (key, label, desc) => `<button class="desk-choice" data-pick="${key}" aria-pressed="false"><b>${label}</b><span>${desc}</span></button>`;
    function choose(onChange = () => {}) {
      const buttons = all('[data-pick]');
      const update = () => {
        buttons.forEach(b => b.setAttribute('aria-pressed', b.dataset.pick === s.choice));
        $('#desk-next').disabled = !s.choice;
        onChange();
      };
      buttons.forEach(b => b.onclick = () => { s.choice = b.dataset.pick; save(); update(); });
      update();
    }
    function switchView(show) {
      save();
      show();
      $('#desk-title').focus({preventScroll: true});
      if ($('#desk-title').getBoundingClientRect().top < 0) $('#desk-title').scrollIntoView({block: 'start'});
    }
    const number = (label, value, caption, mine) => `<div class="desk-result ${mine ? 'mine' : ''}">
      <span>${mine ? '你的选择 · ' : ''}${label}</span><strong>${value}</strong><span>${caption}</span></div>`;

    function wind() {
      const {days, months, total} = D.wind;
      const {daily, paired, single} = windStats(D.wind, s.minimum);
      const windNote = `樟宜站 2019-11，45 hPa。首选${s.choice === 'pair' ? '两次齐全' : '至少一次'}。按日等权，至少一次合格的 ${daily.length} 天为 ${signed(mean(daily))} m/s，两次齐全的 ${paired.length} 天为 ${signed(mean(paired))} m/s。`;
      function step(n) {
        s.step = n;
        switchView(wind);
      }
      if (s.step === 0) {
        display(task.title, task.intro);
        const strip = (label, cells) => `<div class="wind-strip"><span>${label}</span>${cells.join('')}</div>`;
        const slots = [0, 1].map(h => strip(h ? '12:00' : '00:00', days.map((d, i) =>
          `<i class="${d[h] == null ? 'missing' : ''} ${d.includes(null) ? 'single' : ''}" title="11 月 ${i+1} 日 · ${d[h] == null ? '缺测或未通过筛选' : '合格'}"></i>`))).join('');
        panel.innerHTML = `<div class="desk-field" id="coverage">
          <div class="desk-between"><b>11 月的探空记录 <small>45 hPa · UTC</small></b><span><i class="swatch"></i>合格　<i class="swatch missing"></i>缺测或未通过筛选</span></div>
          <div class="strips" role="img" aria-label="${paired.length} 天两次齐全，${single.length} 天只有一次合格">${slots}
          ${strip('日期', days.map((_, i) => '<span>' + (i === 0 || (i+1) % 5 === 0 ? i+1 : '') + '</span>'))}</div>
          <div class="desk-caption" id="selection" aria-live="polite"></div></div>
          <div class="desk-pair">${choice('all', '至少有一次就算', `保留 ${daily.length} 天，覆盖整个月`)}
          ${choice('pair', '两次齐全才算', `保留 ${paired.length} 天，每天的观测时次相同`)}</div>
          ${controls('<span>先算每天的均值，再让入选的每一天权重相同。</span>', next('算出月均风'))}`;
        choose(() => {
          $('#coverage').classList.toggle('paired', s.choice === 'pair');
          $('#selection').textContent = s.choice === 'pair' ? `选中 ${paired.length} 天 · 排除 ${single.length} 天 · 共 ${paired.length*2} 次观测`
            : s.choice ? `选中 ${daily.length} 天 · 共 ${paired.length*2 + single.length} 次观测`
            : `${paired.length} 天两次齐全，另有 ${single.length} 天只有一次合格。`;
        });
        $('#desk-next').onclick = () => step(1);
        result('');
      } else if (s.step === 1) {
        display('同一个月，风向怎么变了？', '两种算法都按天平均。看看哪些日子只被其中一种算法计入。');
        const peak = Math.max(...daily.map(Math.abs));
        const reading = (list, title, key) => number(title, signed(mean(list)) + ' ' + direction(mean(list)), list.length + ' 天 · m/s', s.choice === key);
        panel.innerHTML = `<div class="desk-field">
          <div class="desk-between"><b>日均风速 <small>m/s</small></b><span><i class="swatch"></i>两次齐全　<i class="swatch once"></i>只有一次</span></div>
          <div class="wind-bars" aria-hidden="true">${daily.map((v,i) => `<div><i class="${days[i].includes(null)?'once':''}" style="${v>0?'bottom':'top'}:50%;height:${Math.abs(v)*48/peak}%"></i>
            <span>${i===0 || (i+1)%5===0 ? i+1 : ''}</span></div>`).join('')}</div>
          <div class="desk-caption">横轴为日期。零线上方为西风（+），下方为东风（−）。</div></div>
          <div class="desk-pair">${reading(daily, '至少一次', 'all')}${reading(paired, '两次齐全', 'pair')}</div>
          <p>只有一次合格的 ${single.length} 天，平均风速为 <b>${signed(mean(single))} m/s</b>。算上这些天，月均值从正变成了负。仅凭一个月，还不能决定哪条规则更可靠。</p>
          <details><summary>逐日核对风速（m/s）</summary>
          <table><thead><tr><th>日期</th><th>00 UTC</th><th>12 UTC</th><th>日均</th></tr></thead><tbody>
          ${days.map((d,i) => `<tr><td>11 月 ${i+1} 日</td>${d.map(v=>`<td>${v==null?'—':signed(v)}</td>`).join('')}<td>${signed(daily[i])}</td></tr>`).join('')}</tbody></table></details>
          ${controls(back('重新取样'),next('其他月份也会这样吗？'))}`;
        $('#desk-back').onclick = () => step(0);
        $('#desk-next').onclick = () => step(2);
        result(windNote);
      } else {
        display('换个月份，还会反向吗？', '把这两条规则用于 1990 至 2025 年。提高每月合格天数的门槛，看看哪些月份会退出比较。');
        panel.innerHTML = `<div class="desk-field"><div id="month-count" aria-live="polite"></div>
          <div id="month-track"><i></i></div><div class="desk-between" id="month-label"></div></div>
          <div class="desk-between cutoff"><label for="threshold">每月至少 <b id="minimum"></b> 天两次齐全</label>
          <input type="range" min="15" max="25" value="${s.minimum}" id="threshold"></div>
          <table class="month-list"><caption>原来异号的月份 · 月均风速（m/s）</caption>
          <thead><tr><th>年月</th><th>至少一次</th><th>两次齐全</th><th>齐全天数</th></tr></thead><tbody></tbody></table>
          <p id="month-effect"></p>${controls(back('← 看当月'), '<span>门槛调整属于事后探索</span>')}`;
        const update = () => {
          const {kept, flips, opposite} = windStats(D.wind, s.minimum);
          $('#minimum').textContent = s.minimum;
          $('#month-count').innerHTML = `可比较的 <b>${kept}</b> 个月里，有 <b>${flips}</b> 个月风向判断相反`;
          $('#month-track i').style.width = (kept / total * 100) + '%';
          $('#month-label').innerHTML = `<span>可比 ${kept} 个月</span><span>未达门槛 ${total-kept} 个月</span>`;
          $('.month-list tbody').innerHTML = opposite.map(([m,n,a,b]) => `<tr class="${n<s.minimum?'excluded':''}">
            <td>${ESC(m)}</td><td>${signed(a)}</td><td>${signed(b)}</td><td>${n} · ${n<s.minimum?'排除':'计入'}</td></tr>`).join('');
          $('#month-effect').textContent = s.minimum === 15 ? '试着把门槛提高到 17 天。相反的判断变少了，原因是什么？'
            : `相比 15 天门槛，少了 ${months.length-kept} 个可比月份。${opposite.length===flips?'原来的异号月份都还在。':`原本异号的 ${opposite.length-flips} 个月退出了样本。它们的风速数据并没有改变。`}`;
          result(windNote + ` 1990–2025 年共 ${total} 个月，15 天门槛下 ${months.length} 个月可比，异号月份为 ${opposite.map(r=>r[0]).join('、')}。当前门槛 ${s.minimum} 天，${kept} 个月可比，${flips} 个异号。已看过原始结果，属事后探索。`);
        };
        $('#threshold').oninput = e => { s.minimum = e.target.valueAsNumber; update(); save(); };
        $('#desk-back').onclick = () => step(1);
        update();
      }
    }

    function geometry() {
      const points = [[25,50], [75,50], [50,50-25*Math.sqrt(3)], [50,50+25*Math.sqrt(3)]];
      panel.innerHTML = `<div class="desk-field coloring">
        <div class="diamond"><svg viewBox="0 0 100 100" aria-hidden="true">
        ${edges.map(([a,b])=>`<line x1="${points[a][0]}" y1="${points[a][1]}" x2="${points[b][0]}" y2="${points[b][1]}"/>`).join('')}</svg>
        ${points.map(([x,y],i)=>`<button data-point="${i}" style="left:${x}%;top:${y}%">${letters[i]}</button>`).join('')}</div>
        <div><div id="color-feedback" aria-live="polite"></div><button class="btn" id="bridge"></button></div></div>
        <div id="proof"></div>${controls(back('恢复初始涂色'),next('检查全部 81 种涂法'))}`;
      function update() {
        const bad = conflicts(s.paint, s.bridge);
        const different = s.paint[2] !== s.paint[3];
        all('[data-point]').forEach((b,i)=>{
          b.className = 'tone-' + s.paint[i];
          b.setAttribute('aria-label', `${letters[i]} 点，${colors[s.paint[i]]}色，点按换色`);
        });
        all('.diamond line').forEach((line,i)=>{
          const [a,b] = edges[i];
          line.classList.toggle('absent', i===4 && !s.bridge);
          line.classList.toggle('conflict', bad.includes(letters[a]+letters[b]));
        });
        const state = different ? 'C、D 异色' : 'C、D 同色';
        const info = bad.length ? '同色冲突边为 ' + bad.join('、') : '所有实线都符合要求';
        $('#color-feedback').innerHTML = `<strong>${state}</strong><span>${info}</span>`;
        $('#bridge').textContent = s.bridge ? '暂时移除 AB 边' : '恢复 AB 边';
        $('#desk-next').hidden = s.revealed;
        const counts = s.revealed ? [enumerate(true), enumerate(false)] : [];
        $('#proof').innerHTML = s.revealed ? `<table><thead><tr><th>约束</th><th>合法涂法</th><th>C、D 同色</th><th>C、D 异色</th></tr></thead>
          <tbody>${counts.map(({legal,different},i)=>`<tr class="${s.bridge===!i?'active':''}"><td>${i?'移除':'保留'} AB</td><td>${legal}</td><td>${legal-different}</td><td>${different}</td></tr>`).join('')}</tbody></table>
          <p>${s.bridge?'A、B 必须异色。C 和 D 都与它们相连，所以只剩同一种颜色可选。移除 AB 再试试。':'移除 AB 后，A、B 可以同色，C、D 就能分别用另两色。这个反例只适用于删边后的图。'}</p>` : '';
        result(s.revealed || (!bad.length && different) ? `${s.bridge?'保留':'移除'} AB。A、B、C、D 依次为${s.paint.map(i=>colors[i]).join('、')}。${state}，${info}。${s.revealed?`页面枚举每组约束下的 81 种赋色，合法且 C、D 异色的涂法分别为保留 AB 时 ${counts[0].different} 种、删边后 ${counts[1].different} 种。`:''}` : '');
      }
      all('[data-point]').forEach((b,i)=>b.onclick=()=>{s.paint[i]=(s.paint[i]+1)%3; update(); save();});
      $('#bridge').onclick=()=>{s.bridge=!s.bridge; update(); save();};
      $('#desk-next').onclick=()=>{s.revealed=true; update(); save();};
      $('#desk-back').onclick=()=>{s.paint=[0,1,2,2]; s.revealed=false; s.bridge=true; update(); save();};
      update();
    }

    function oracle() {
      const hits = n => D.examples.filter(x => x[2].length <= n);
      const uncertain = rows => rows.filter(x => x[3]);
      const sample = ([piece, line, gap]) => `<div class="sample"><b>${ESC(piece)} · ${line}</b>
        <span>叀<em>${ESC(gap.join(''))}</em>用</span></div>`;
      const added = uncertain(hits(4)).filter(x => x[2].length === 4);
      const pieces = [...new Set(added.map(x=>x[0]))];
      const count = n => `最多 ${n} 字时匹配 ${hits(n).length} 处，含疑字 ${uncertain(hits(n)).length} 处`;
      panel.innerHTML = `<div class="desk-field glyphs"><p>叀 <span>□</span> <span>茲</span> 用</p>
        <div class="desk-caption">“叀”和“用”中间隔了两字。□ 表示残缺，方括号里的编号也按一个字算。</div></div>
        <div class="switch" aria-label="最大间隔">${[3,4].map(n=>`<button data-limit="${n}">最多 ${n} 字</button>`).join('')}</div>
        <div id="tally" aria-live="polite"></div><details><summary>查看该条件下的含疑字片段</summary><div id="matches-oracle"></div></details>`;
      const draw = () => {
        all('[data-limit]').forEach(b => {
          b.classList.toggle('active', Number(b.dataset.limit) === s.gap);
          b.setAttribute('aria-pressed', Number(b.dataset.limit) === s.gap);
        });
        const rows = hits(s.gap), subset = uncertain(rows);
        $('#tally').innerHTML = `<div class="desk-pair">${number('全部匹配', rows.length+' 处', '按片段计数')}
          ${number('含疑字', subset.length+' 处', `涉及 ${new Set(subset.map(x=>x[0])).size} 片甲骨`)}</div>` +
          (s.gap===4 ? `<p>新增 ${rows.length-hits(3).length} 处匹配，其中 ${added.length} 处含疑字，来自 ${pieces.length} 片甲骨。</p>${added.map(sample).join('')}`
            : '<p>放宽到四个字，再看新增片段来自哪里。</p>');
        $('#matches-oracle').innerHTML = subset.map(sample).join('');
        result(s.gap === 4 ? `${count(3)}。${count(4)}。新增含疑字的片号为 ${pieces.join('、')}。` : count(3)+'。');
      };
      all('[data-limit]').forEach(b=>b.onclick=()=>{s.gap=Number(b.dataset.limit); draw(); save();});
      draw();
    }

    function ice() {
      panel.innerHTML = `<div class="desk-field ice-view">${stage()}</div>
        <div id="energy-choice" class="desk-pair">${choice('all','四个模型一致','能量差同号')}${choice('pair','模型有分歧','能量差不同号')}</div>
        <div id="energy-result" aria-live="polite"></div>${controls(back('重新判断'),next('对照四种模型'))}`;
      const update = () => {
        $('#energy-choice').hidden = $('#desk-next').hidden = s.revealed;
        $('#desk-back').hidden = !s.revealed;
        const values = D.energy[s.size];
        const agree = values.every(v=>Math.sign(v)===Math.sign(values[0]));
        const answer = agree ? '四个模型一致' : '模型有分歧';
        const details = values.map((x,i)=>`${models[i]} ${signed(x,1)}`).join('，');
        const prediction = `你对 ${s.guessedSize} 个水分子的预判是「${s.choice==='all'?'四个模型一致':'模型有分歧'}」。`;
        $('#energy-result').innerHTML = s.revealed ? `<h3>${s.size} 个水分子 · ${answer}</h3>
          <p>${prediction}</p>
          <p>能量差为负，含冰核结构能量更低。差值为正，无冰核结构能量更低。</p>
          <div class="energy-grid">${values.map((x,i)=>number(models[i],signed(x,1),x===0?'能量相同':x<0?'含冰核更低':'无冰核更低')).join('')}</div>
          <p class="small">差值单位 kJ/mol。初步搜索到的结构不一定是全局最低能量结构。</p>
          <details><summary>查看全部分子数</summary><div class="scroll"><table><thead><tr><th>分子数</th>${models.map(m=>`<th>${m}</th>`).join('')}</tr></thead>
          <tbody>${Object.entries(D.energy).map(([n,v])=>`<tr class="${+n===s.size?'active':''}"><td>${n}</td>${v.map(x=>`<td>${signed(x,1)}</td>`).join('')}</tr>`).join('')}</tbody></table></div></details>` : '';
        result(s.revealed ? `${prediction}${s.size} 个水分子，含冰核减去无冰核的能量差（kJ/mol）：${details}。${answer}。` : '');
      };
      choose();
      $('#desk-next').onclick=()=>{s.guessedSize=s.size; s.revealed=true; update(); save();};
      $('#desk-back').onclick=()=>{s.revealed=false; update(); save();};
      model(s.size, n=>{ if(n!==s.size){s.size=n; save();} update(); });
    }

    function transit() {
      const totals = [combined, ...groups];
      const pooled = score(combined), average = mean(groups.map(score));
      panel.innerHTML = `<div class="desk-field"><div class="barhead">图 9 · 预测结果　/　单位：条</div>
        <div class="tss-grid">${combined.map((n,i)=>`<div>${['真负例','误报','漏报','真正例'][i]}<strong>${n.toLocaleString()}</strong></div>`).join('')}</div>
        <div class="desk-caption">TSS = 命中率 − 误报率。两组各有 15 万条预测，类别占比可以不同。</div></div>
        <div id="calc-choice" class="desk-pair">${choice('all','得分相同','总数和预测都没变')}${choice('pair','得分不同','各组的分母可能不同')}</div>
        <div id="calc-result" aria-live="polite"></div>${controls(back('重新判断'),next('复算两种得分'))}`;
      const update = () => {
        $('#calc-choice').hidden = $('#desk-next').hidden = s.revealed;
        $('#desk-back').hidden = !s.revealed;
        $('#calc-result').innerHTML = s.revealed ? `<div class="desk-pair">
          ${number('合并计算',pooled.toFixed(2),pooled.toFixed(10))}${number('两组等权平均',average.toFixed(2),average.toFixed(10))}</div>
          <p>你预判两种得分${s.choice==='all'?'相同':'不同'}。这个人为构造把漏报全放进 A 组，误报全放进 B 组。分开计算时，正负例的分母都变了。论文正文报告的 0.97 可以这样得到，但原作者的算法仍待核对。</p>
          <div class="scroll"><table><thead><tr><th>分组</th><th>真负例</th><th>误报</th><th>漏报</th><th>真正例</th><th>TSS</th></tr></thead>
          <tbody>${totals.map((c,i)=>`<tr><td>${['合计','A','B'][i]}</td>${c.map(x=>`<td>${x.toLocaleString()}</td>`).join('')}<td>${score(c).toFixed(6)}</td></tr>`).join('')}</tbody></table></div>` : '';
        result(s.revealed ? `预判两种得分${s.choice==='all'?'相同':'不同'}。图 9 合计 TSS ${pooled.toFixed(10)}，构造的两组等权平均为 ${average.toFixed(10)}。` : '');
      };
      choose();
      $('#desk-next').onclick=()=>{s.revealed=true; update(); save();};
      $('#desk-back').onclick=()=>{s.revealed=false; update(); save();};
      update();
    }
    ({ wind, math: geometry, oracle, ice, transit })[id]();
  }

  return { open, windStats, conflicts, enumerate, restore, groups, score, combined };
})();
