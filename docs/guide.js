'use strict'
document.querySelectorAll('.terminal').forEach(terminal => {
  const content = terminal.querySelector('code')
  const text = content.textContent.trim()
  content.textContent = ''
  for(const command of text.split('\n')){
    const line = document.createElement('span')
    line.className = 'line'
    for (const part of command.split(/( +)/)) {
      if (part.startsWith('--')) {
        const flag = document.createElement('span')
        flag.style.whiteSpace = 'nowrap'
        flag.textContent = part
        line.appendChild(flag)
      } else {
        line.appendChild(document.createTextNode(part))
      }
    }
    content.appendChild(line)
  }
  const copy = document.createElement('button')
  copy.type = 'button'
  copy.innerHTML = '<svg class="icon" aria-hidden="true"><use href="#copy"/></svg><span aria-live="polite">Copy</span>'
  const status = copy.querySelector('span')
  let timer
  copy.addEventListener('click',async () => {
    let ok = false
    try {await navigator.clipboard.writeText(text + '\n'); ok = true} catch {
      const box = document.createElement('textarea')
      box.value = text + '\n'
      Object.assign(box.style,{position:'fixed',left:'-100vw',top:'0'})
      document.body.appendChild(box)
      box.select()
      try {ok = document.execCommand('copy')} catch {}
      box.remove()
      copy.focus({preventScroll:true})
    }
    if(!ok){
      const range = document.createRange()
      range.selectNodeContents(content)
      const selection = window.getSelection()
      selection.removeAllRanges()
      selection.addRange(range)
    }
    status.textContent = ok ? 'Copied' : 'Selected • copy manually'
    clearTimeout(timer)
    timer = setTimeout(()=>{status.textContent='Copy'},2500)
  })
  terminal.querySelector('.bar').appendChild(copy)
})
const choices = Array.from(document.querySelectorAll('.choices a'))
const lessons = Array.from(document.querySelectorAll('.lesson'))
const section = document.getElementById('tutorials')
function openLesson(hash, jump = false) {
  const target = choices.some(a=>a.hash===hash) ? hash : '#matrix'
  choices.forEach(a=>{
    a.classList.toggle('active',a.hash===target)
    if (a.hash===target) a.setAttribute('aria-current','true')
    else a.removeAttribute('aria-current')
  })
  lessons.forEach(lesson=>{lesson.hidden = '#'+lesson.id!==target})
  section.classList.add('enhanced')
  if(jump) section.scrollIntoView({block:'start'})
}
choices.forEach(a=>a.addEventListener('click',e=>{
  if(e.ctrlKey||e.shiftKey||e.metaKey||e.altKey)return
  e.preventDefault()
  openLesson(a.hash)
  if(a.hash!==location.hash) history.pushState(null,'',a.hash)
}))
function matchLesson(){
  if (choices.some(a=>a.hash===location.hash)) openLesson(location.hash,true)
}
openLesson(location.hash)
window.addEventListener('load',matchLesson)
window.addEventListener('hashchange',matchLesson)
const profiles = [
  [0.9953186778211217,0.514792899408284,0.5930966666098134,'The score of 0.0047 gives a Loss confidence of 0.9953. This genome also falls within the Loss reference distance, so both checks pass.'],
  [0.9602613356169248,0.22502030869212022,0.5835879173334615,'The score of 0.9603 supports Enriched. The nearest Enriched reference has a distance of 0.2250, so both checks pass.'],
  [0.7324255370580344,0.3031458531935176,0.5930966666098134,'With a score of 0.2676, this genome leans toward Loss. Its reference is close enough, but its confidence of 0.7324 falls below 0.80.']
]
function displayCheck(gauge,value,limit,min) {
  const ok = min ? value>=limit : value<=limit
  gauge.classList.toggle('good',ok)
  const relation = min ? (ok ? '≥' : '<') : (ok ? '≤' : '>')
  gauge.querySelector('span').textContent = [value.toFixed(4),relation,limit.toFixed(4),'·',ok?'Pass':'Fail'].join(' ')
  const bar = gauge.querySelector('.track')
  bar.style.setProperty('--value',value*100+'%')
  bar.style.setProperty('--limit',limit*100+'%')
}
const picks=document.querySelectorAll('.pick button')
picks.forEach(button=>button.addEventListener('click',()=>{
  picks.forEach(b=>b.setAttribute('aria-pressed',String(b===button)))
  const [confidence,distance,cutoff,message] = profiles[Number(button.dataset.idx)]
  const bars = document.querySelectorAll('.gauge')
  displayCheck(bars[0],confidence,0.8,true)
  displayCheck(bars[1],distance,cutoff,false)
  document.querySelector('.readout p').textContent=message
}))
