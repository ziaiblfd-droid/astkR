const $ = s => document.querySelector(s)
const all = s => [...document.querySelectorAll(s)]
const chapters = all('main section')
const menu = $('#menu')
const language = $('#language')
const english = document.documentElement.lang === 'en'
const finder = $('#finder')
const zoom = $('#zoom')
const field = $('#finder input')
const icon = name => `<img class="icon" src="icons/${name}.svg" alt="">`
const toggle = open => {
  document.body.classList.toggle('open',open)
  menu.setAttribute('aria-expanded',open)
  menu.innerHTML = icon(open ? 'x' : 'menu')
}
menu.onclick = () => toggle(!document.body.classList.contains('open'))
language.ontoggle = () => {
  if (language.open) toggle(false)
}
document.addEventListener('focusin', e => {
  if (!language.contains(e.target)) language.open = false
})
$('main').addEventListener('click', () => toggle(false))
document.addEventListener('click', e => {
  if (!language.contains(e.target) || e.target.closest('#language a')) language.open = false
  const a = e.target.closest('a[href^="#"]')
  if (!a) return
  toggle(false)
  finder.close()
  if (a.hash === location.hash) route()
})
let heads = []
const languages = all('#language a')
function highlight() {
  // Near the end of a short chapter the requested heading may not scroll to the top.
  const target = heads.find(h => h.id === location.hash.slice(1))
  const top = target?.getBoundingClientRect().top
  const current = top >= 58 && top < innerHeight ? target :
    heads.findLast(h => h.getBoundingClientRect().top < 135)
  const id = current?.id || $('main section:not([hidden])').id
  for (const link of languages) {
    if (link.hash !== '#'+id) link.hash = id
  }
  all('#toc a').forEach((a,i)=>a.classList.toggle('current', heads[i] === (current || heads[0])))
}
function route() {
  const target = document.getElementById(location.hash.slice(1))
  const page = target?.closest('main section') || chapters[0]
  chapters.forEach(s=>s.hidden=s!==page)
  document.title = page.querySelector('h1').textContent+' · astkR'
  all('nav a').forEach(a=>{
    if(a.hash==='#'+page.id) a.setAttribute('aria-current','page')
    else a.removeAttribute('aria-current')
  })
  heads = [...page.querySelectorAll('h2')]
  $('#toc').replaceChildren(...heads.map(h=>{
    const a = document.createElement('a')
    a.href='#'+h.id
    a.textContent=h.textContent
    return a
  }))
  if (target?.tagName==='H2') target.scrollIntoView()
  else window.scrollTo(0,0)
  const active = $('nav a[aria-current]')
  if (active.offsetTop+$('nav').offsetTop > $('nav').scrollTop+$('nav').clientHeight ||
      active.offsetTop < $('nav').scrollTop) $('nav').scrollTop=active.offsetTop-140
  highlight()
}
window.addEventListener('hashchange',route)
window.addEventListener('scroll',highlight,{passive:true})
const index = []
for(const page of chapters) {
  let entry
  for (const el of page.children) {
    if (el.matches('h1,h2')) {
      entry = {title:page.querySelector('h1').textContent,subtitle:el.matches('h2')?el.textContent:'',
               id:el.id||page.id, text:''}
      index.push(entry)
    } else if(entry && !el.matches('footer')) entry.text+=' '+el.textContent.trim()
  }
}
function search() {
  const q = field.value.trim().toLowerCase()
  const matches = index.filter(x=>q ? [x.title,x.subtitle,x.text].join(' ').toLowerCase().includes(q):!x.subtitle)
  const list = $('#hits')
  list.replaceChildren()
  if (!matches.length) list.textContent=english ? 'No matching chapters. Try a different keyword.' : '没有匹配的章节，请换一个关键词。'
  for (const m of matches) {
    const a = document.createElement('a')
    a.href='#'+m.id
    a.textContent=m.title+(m.subtitle?' / '+m.subtitle:'')
    if (q) {
      const snippet=document.createElement('small')
      const i=Math.max(0,m.text.toLowerCase().indexOf(q)-20)
      snippet.textContent=(i?'…':'')+m.text.slice(i,i+95)
      a.append(snippet)
    }
    list.append(a)
  }
  list.scrollTop=0
}
$('#search').onclick=()=>{toggle(false);finder.showModal();field.select();search()}
field.oninput=search
field.onkeydown=e=>{
  if (e.key==='Enter') {e.preventDefault();$('#hits a')?.click()}
  if (e.key==='ArrowDown') {e.preventDefault();$('#hits a')?.focus()}
}
document.addEventListener('keydown',e=>{
  if (e.key==='/' && !finder.open && !zoom.open) {e.preventDefault();$('#search').click()}
  if (e.key==='Escape') {
    toggle(false)
    if (language.open) {
      language.open = false
      $('#language summary').focus()
    }
  }
})
for (const pre of all('pre')) {
  const text = pre.textContent.trimEnd()
  const bar=document.createElement('div')
  bar.className='toolbar'
  bar.textContent=pre.firstChild.className.replace('language-','').toUpperCase()
  const copy=document.createElement('button')
  copy.title=english ? 'Copy code' : '复制代码'
  copy.setAttribute('aria-label',copy.title)
  copy.innerHTML=icon('copy')
  copy.onclick=async()=>{
    try {
      await navigator.clipboard.writeText(text)
      copy.innerHTML=icon('check')
    } catch {
      const range=document.createRange()
      range.selectNodeContents(pre)
      getSelection().removeAllRanges()
      getSelection().addRange(range)
      copy.textContent=english ? 'Text selected. Copy manually.' : '已选中，请手动复制'
    }
    setTimeout(()=>copy.innerHTML=icon('copy'),1800)
  }
  bar.append(copy)
  pre.before(bar)
}
for (const a of all('figure a')) a.onclick=e=>{
  e.preventDefault()
  const img=$('#zoom > img')
  img.src=a.href
  img.alt=a.firstChild.alt
  zoom.showModal()
}
zoom.onclick=()=>zoom.close()
finder.onclick=e=>{if(e.target===finder)finder.close()}
$('#psi').oninput=e=>{
  const v=Number(e.target.value)
  $('#inc').textContent=v+' TPM'
  $('#exc').textContent=(100-v)+' TPM'
  $('#ratio').textContent=(v/100).toFixed(2)
}
route()
