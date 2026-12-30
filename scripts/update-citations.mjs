// Reads citation counts from Ajay's public Google Scholar profile into citations.json.
// One request per run. If Scholar refuses or the page looks wrong, the last good
// numbers stay in place. The file is rewritten only when a count changes.
//   node scripts/update-citations.mjs            fetch the profile
//   node scripts/update-citations.mjs page.html  read a saved copy instead (for testing)
import { readFile, writeFile } from "node:fs/promises";

const USER = "qJM0sOIAAAAJ";
const PROFILE = `https://scholar.google.com/citations?user=${USER}&hl=en&pagesize=100`;
const OUT = new URL("../citations.json", import.meta.url);

const decode = (s) => s.replace(/<[^>]+>/g, "")
  .replace(/&#(\d+);/g, (_, n) => String.fromCodePoint(+n)).replace(/[\u2010\u2011]/g, "-")
  .replace(/&quot;/g, '"').replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/&amp;/g, "&").trim();

export function parse(html) {
  const cells = [...html.matchAll(/<td class="gsc_rsb_std">(\d+)<\/td>/g)].map((m) => +m[1]);
  const papers = {};
  for (const [row] of html.matchAll(/<tr class="gsc_a_tr">.*?<\/tr>/gs)) {
    const title = row.match(/class="gsc_a_at"[^>]*>(.*?)<\/a>/s);
    const count = row.match(/class="gsc_a_ac[^"]*"[^>]*>(\d*)<\/a>/);
    if (title && count) papers[decode(title[1])] = +count[1] || 0;
  }
  if (cells.length < 6 || !Object.keys(papers).length) throw new Error("the page is not a readable profile (Scholar may be asking for a captcha)");
  return { total: cells[0], hIndex: cells[2], papers };
}

async function main() {
  const old = JSON.parse(await readFile(OUT, "utf8"));
  try {
    let html;
    if (process.argv[2]) html = await readFile(process.argv[2], "utf8");
    else {
      const res = await fetch(PROFILE, { headers: { "User-Agent": "portfolio-citation-updater/1.0", "Accept-Language": "en" } });
      if (!res.ok) throw new Error(`Scholar answered HTTP ${res.status}`);
      html = await res.text();
    }
    const now = parse(html);
    if (now.total < old.total / 2) throw new Error(`total fell from ${old.total} to ${now.total}, which looks wrong`);
    const same = JSON.stringify(now) === JSON.stringify({ total: old.total, hIndex: old.hIndex, papers: old.papers });
    if (same) { console.log(`Citations: ${now.total} (unchanged since ${old.updated})`); return; }
    await writeFile(OUT, JSON.stringify({ updated: new Date().toISOString().slice(0, 10), ...now }, null, 2) + "\n");
    console.log(`Citations: ${now.total}`);
  } catch (err) {
    console.log(`::warning::Kept the numbers from ${old.updated}: ${err.message}`);
    process.exitCode = 1;
  }
}
main();
