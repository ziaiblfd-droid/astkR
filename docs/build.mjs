// Run in docs/ with marked 15.0.12 installed to refresh the static manual.
import { readFileSync, writeFileSync } from 'node:fs'
import { marked } from 'marked'
const guide = readFileSync('guide.md', 'utf8')
const parts = guide.split(/^<!-- (\w+) (\S+) (.+?) -->\r?$/m)
const pages = []
for (let n=1; n<parts.length; n+=4) {
  const [id,group,label,md] = parts.slice(n,n+4)
  let pos = 0
  const body = marked.parse(md)
    .replace(/<h2>/g, () => `<h2 id="${id}-${++pos}">`)
    .replace(/<p><img src="(img\/[^"]+)" alt="\w+\|([^"]+)"><\/p>/g,
      '<figure><a href="$1" title="放大图片"><img loading="lazy" src="$1" alt="$2"></a><figcaption>$2</figcaption></figure>')
    .replaceAll('<table>','<div class="table"><table>').replaceAll('</table>','</table></div>')
    .replace(/href="(files\/[^"]+)"/g,'download href="$1"')
  pages.push({id,group,label,body})
}
const icon = name => `<img class="icon" src="icons/${name}.svg" alt="">`
const nav = pages.map(({id,group,label},i) =>
  `${group !== pages[i-1]?.group ? `<h3>${group}</h3>` : ''}
  <a href="#${id}"><span>${String(i+1).padStart(2,'0')}</span>${label}</a>`).join('')
const chapters = pages.map(({id,group,label,body},i) =>
  `<section id="${id}"><div class="crumb">${group}${icon('chevron-right')}${label}</div>
  ${body}
  <footer>${i ? `<a href="#${pages[i-1].id}">${icon('arrow-left')}${pages[i-1].label}</a>` : ''}
  ${i+1<pages.length ? `<a class="next" href="#${pages[i+1].id}">${pages[i+1].label}${icon('arrow-right')}</a>` : ''}</footer>
  </section>`).join('\n')
writeFileSync('index.html', `<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>astkR 使用手册</title><meta name="description" content="用 iMEF1 学习 astkR：从 RNA-seq、ChIP-seq 到差异剪接、序列特征、功能富集、表观分析与机器学习。">
<link rel="icon" href="icons/dna.svg"><link rel="stylesheet" href="style.css"><script defer src="manual.js"></script></head>
<body><header><div class="top">
<button id="menu" title="章节目录" aria-label="章节目录" aria-expanded="false">${icon('menu')}</button>
<a class="brand" href="#intro">${icon('dna')}astkR</a><span class="version">0.6.1</span>
<span class="title">中文使用手册</span>
<button id="search" title="搜索文档" aria-label="搜索文档">${icon('search')}<span>搜索文档</span><kbd>/</kbd></button>
<a class="repo" href="https://github.com/ziaiblfd-droid/astkR" aria-label="GitHub">${icon('github')}<span>GitHub</span></a></div></header>
<div class="layout"><nav aria-label="章节目录">${nav}</nav><main>${chapters}</main>
<aside><h3>本页目录</h3><div id="toc"></div>
<a href="files/imef1.zip" download>${icon('download')}示例文件</a></aside></div>
<dialog id="finder" aria-label="搜索文档"><form method="dialog">${icon('search')}<input type="search" placeholder="搜索章节、函数或文件名" aria-label="关键词" autofocus><button title="关闭">${icon('x')}</button></form><div id="hits"></div></dialog>
<dialog id="zoom" aria-label="放大图片"><button title="关闭">${icon('x')}</button><img alt=""></dialog>
</body></html>`)
