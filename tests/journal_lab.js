'use strict';
// Run the same computations as the browser, without DOM or third-party dependencies.
const fs = require('node:fs');
const assert = require('node:assert/strict');
const vm = require('node:vm');
const code = fs.readFileSync('docs/site/journal/lab.js', 'utf8');
const desk = vm.runInNewContext(code + '\nresearchDesk;');
const data = {
  days: [[-3, null], [null, 0], [3, 1]],
  months: [['A', 15, -1, 1], ['B', 16, 0, -1], ['C', 17, 1, -2], ['D', 23, 1, 1]],
};
const wind = desk.windStats(data, 15);
assert.deepEqual([...wind.daily], [-3, 0, 2]);
assert.deepEqual([...wind.paired], [2]);
assert.deepEqual([...wind.single], [-3, 0]);
assert.equal(wind.flips, 2);
assert.equal(wind.kept, 4);
assert.equal(desk.windStats(data, 17).kept, 2);
assert.equal(desk.windStats(data, 17).flips, 1);
assert.equal(desk.windStats(data, 23).flips, 0);

// Fixed edge AB: 3 choices for A, 2 for B, forced C and D. Without AB,
// A=B adds 3*2*2 assignments, of which 3*2 have different C and D.
assert.deepEqual({...desk.enumerate(true)}, {legal: 6, different: 0});
assert.deepEqual({...desk.enumerate(false)}, {legal: 18, different: 6});
assert.deepEqual([...desk.conflicts([1, 1, 0, 2], true)], ['AB']);
assert.equal(desk.conflicts([1, 1, 0, 2], false).length, 0);
assert.equal(desk.conflicts([0, 1, 2, 2], true).length, 0);
assert.deepEqual([...desk.combined], [149310, 463, 2475, 147752]);
for (const group of desk.groups) assert.equal(group.reduce((x,y) => x+y), 150000);
assert.equal(desk.score(desk.combined).toFixed(10), '0.9804335874');
assert.equal((desk.groups.map(desk.score).reduce((x,y) => x+y) / 2).toFixed(10), '0.9699984194');

// Stale or malformed local storage cannot introduce invalid controls.
const bad = desk.restore({paint: [0, 1, 2, 8], minimum: 0, size: 101, choice: 'other', step: 2, note: 3});
assert.equal(bad.minimum, 15);
assert.equal(bad.size, 150);
assert.equal(bad.step, 0);
assert.equal(bad.note, '');
assert.deepEqual([...bad.paint], [0, 1, 2, 2]);
const ok = desk.restore({minimum: 17, choice: 'pair', step: 2, note: '样本是否变了？'});
assert.equal(ok.minimum, 17);
assert.equal(ok.step, 2);
assert.equal(ok.note, '样本是否变了？');
