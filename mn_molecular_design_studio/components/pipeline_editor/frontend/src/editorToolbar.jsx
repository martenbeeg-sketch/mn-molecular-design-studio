import React, {useEffect, useRef, useState} from 'react';

// Small inline icons keep the editor usable on isolated workstations.
const paths = {
  back: 'M20 12H4 M11 5l-7 7 7 7',
  undo: 'M9 5l-6 6 6 6 M3 11h11a6 6 0 0 1 6 6v2',
  redo: 'M15 5l6 6-6 6 M21 11H10a6 6 0 0 0-6 6v2',
  plus: 'M12 5v14 M5 12h14',
  steps: 'M9 6h12 M9 12h12 M9 18h12 M3 6h1 M3 12h1 M3 18h1',
  settings: 'M3 7h3m5 0h10 M3 17h10m5 0h3 M6 7a2.5 2.5 0 1 0 5 0a2.5 2.5 0 1 0-5 0 M13 17a2.5 2.5 0 1 0 5 0a2.5 2.5 0 1 0-5 0',
  more: 'M5 12h.2M12 12h.2M19 12h.2',
  play: 'M7 4l13 8-13 8z',
  edit: 'M15 5l4 4 M4 20l5-1L21 7l-4-4L5 15z',
  check: 'M5 12l5 5L20 6',
};

export function Icon({name}) {
  return <svg width="16" height="16" viewBox="0 0 24 24" fill={name==='play'?'currentColor':'none'}
    stroke="currentColor" strokeWidth={name==='more'?3.5:1.9} strokeLinecap="round" strokeLinejoin="round"
    aria-hidden="true"><path d={paths[name]}/></svg>;
}

export function MoreActions({children}) {
  const [open, setOpen] = useState(false);
  const area = useRef(null);
  const trigger = useRef(null);
  useEffect(()=>{
    if (!open) return;
    const dismiss = event => {
      if (!area.current?.contains(event.target)) setOpen(false);
    };
    document.addEventListener('pointerdown', dismiss);
    document.addEventListener('focusin', dismiss);
    return () => {
      document.removeEventListener('pointerdown', dismiss);
      document.removeEventListener('focusin', dismiss);
    };
  },[open]);
  function handleKey(event) {
    if (!open) return;
    if (event.key === 'Escape') {
      event.stopPropagation();
      setOpen(false);
      trigger.current.focus();
    }
    if (['ArrowDown', 'ArrowUp'].includes(event.key)) {
      event.preventDefault();
      const items = Array.from(area.current.querySelectorAll('.more-popup button:enabled'));
      const index = items.indexOf(document.activeElement);
      const next = index === -1 ? (event.key==='ArrowDown'?0:items.length-1)
        : (index + (event.key==='ArrowDown'?1:-1) + items.length) % items.length;
      items[next]?.focus();
    }
  }
  return <div ref={area} className="more-actions" onKeyDown={handleKey}>
    <button ref={trigger} aria-label="More" title="More actions" aria-expanded={open}
      aria-controls={open?'more-popup':undefined} onClick={()=>setOpen(!open)}><Icon name="more"/></button>
    {open && <div id="more-popup" role="group" aria-label="More actions" className="more-popup"
      onClick={event=>{if(event.target.closest('button:enabled'))setOpen(false);}}>
      {children}
    </div>}
  </div>;
}
