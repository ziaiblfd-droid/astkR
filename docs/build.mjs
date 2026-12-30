// Run in docs/ with marked 15.0.12 installed to refresh both static manuals.
import { readFileSync, writeFileSync } from 'node:fs'
import { deepStrictEqual } from 'node:assert'
import { marked } from 'marked'
const icon = name => `<img class="icon" src="icons/${name}.svg" alt="">`

function chaptersFor(file, zoom) {
  const guide = readFileSync(file, 'utf8').replaceAll('\r\n', '\n')
  const parts = guide.split(/^<!-- (\w+) (\S+) (.+?) -->$/m)
  const pages = []
  for (let n=1; n<parts.length; n+=4) {
    const [id,group,label,md] = parts.slice(n,n+4)
    let pos = 0
    const body = marked.parse(md)
      .replace(/<h2>/g, () => `<h2 id="${id}-${++pos}">`)
      .replace(/<p><img src="(img\/[^"]+)" alt="\w+\|([^"]+)"><\/p>/g,
        `<figure><a href="$1" title="${zoom}"><img loading="lazy" src="$1" alt="$2"></a><figcaption>$2</figcaption></figure>`)
      .replaceAll('<table>','<div class="table"><table>').replaceAll('</table>','</table></div>')
      .replace(/href="(files\/[^"]+)"(?! download)/g,'download href="$1"')
    const commands = [...md.matchAll(/```(r|bash)\n([\s\S]*?)```/g)]
      .map(m => m[2].replace(/[ \t]*#.*$/gm, '').trim())
    pages.push({id,group:group.replaceAll('_',' '),label,body,pos,commands})
  }
  return pages
}
const zh = chaptersFor('guide.md', '放大图片')
const en = chaptersFor('guide.en.md', 'Enlarge figure')
// Section links and runnable examples must stay in sync across translations.
const signature = pages => pages.map(({id,pos,commands}) => ({id,pos,commands}))
deepStrictEqual(signature(en), signature(zh))

for (const [lang, pages, output] of [['zh-CN',zh,'index.html'],['en',en,'en.html']]) {
const t = (cn, english) => lang === 'en' ? english : cn
const nav = pages.map(({id,group,label},i) =>
  `${group !== pages[i-1]?.group ? `<h3>${group}</h3>` : ''}
  <a href="#${id}"><span>${String(i+1).padStart(2,'0')}</span>${label}</a>`).join('')
const chapters = pages.map(({id,group,label,body},i) =>
  `<section id="${id}"><div class="crumb">${group}${icon('chevron-right')}${label}</div>
  ${body}
  <footer>${i ? `<a href="#${pages[i-1].id}">${icon('arrow-left')}${pages[i-1].label}</a>` : ''}
  ${i+1<pages.length ? `<a class="next" href="#${pages[i+1].id}">${pages[i+1].label}${icon('arrow-right')}</a>` : ''}</footer>
  </section>`).join('\n')
const menu = t('章节目录','Chapters')
const search = t('搜索文档','Search manual')
const close = t('关闭','Close')
const language = (code, file, text) => `<a lang="${code}" hreflang="${code}" href="${file}"${lang===code ? ' aria-current="true"' : ''}>${text}</a>`
writeFileSync(output, `<!doctype html>
<html lang="${lang}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${pages[0].label} · astkR</title><meta name="description" content="${t('用 iMEF1 学习 astkR：从 RNA-seq、ChIP-seq 到差异剪接、序列特征、功能富集、表观分析与机器学习。','Learn astkR with iMEF1 data: RNA-seq and ChIP-seq, differential splicing, sequence features, enrichment, epigenetic profiles and machine learning.')}">
<link rel="alternate" hreflang="zh-CN" href="index.html"><link rel="alternate" hreflang="en" href="en.html">
<link rel="icon" href="icons/dna.svg"><link rel="stylesheet" href="style.css"><script defer src="manual.js"></script></head>
<body><header><div class="top">
<button id="menu" title="${menu}" aria-label="${menu}" aria-expanded="false">${icon('menu')}</button>
<a class="brand" href="#intro">${icon('dna')}astkR</a><span class="version">0.6.1</span>
<span class="title">${t('中文使用手册','User manual')}</span>
<button id="search" title="${search}" aria-label="${search}">${icon('search')}<span>${search}</span><kbd>/</kbd></button>
<details id="language"><summary lang="en">Language ${icon('chevron-right')}</summary>
<div>${language('zh-CN','index.html','中文')}${language('en','en.html','English')}</div></details>
<a class="repo" href="https://github.com/ziaiblfd-droid/astkR" aria-label="GitHub">${icon('github')}<span>GitHub</span></a></div></header>
<div class="layout"><nav aria-label="${menu}">${nav}</nav><main>${chapters}</main>
<aside><h3>${t('本页目录','On this page')}</h3><div id="toc"></div>
<a href="files/imef1.zip" download>${icon('download')}${t('示例文件','Example files')}</a></aside></div>
<dialog id="finder" aria-label="${search}"><form method="dialog">${icon('search')}<input type="search" placeholder="${t('搜索章节、函数或文件名','Search chapters, functions or files')}" aria-label="${t('关键词','Keywords')}" autofocus><button title="${close}">${icon('x')}</button></form><div id="hits"></div></dialog>
<dialog id="zoom" aria-label="${t('放大图片','Enlarge figure')}"><button title="${close}">${icon('x')}</button><img alt=""></dialog>
</body></html>`)
}
