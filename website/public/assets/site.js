(() => {
  const root = document.documentElement;
  root.classList.add('js');
  const system = matchMedia('(prefers-color-scheme: dark)');
  let theme;
  try { theme = localStorage.getItem('cloneone-theme'); } catch {}
  root.dataset.theme = theme || (system.matches ? 'dark' : 'light');
  system.addEventListener('change', () => {
    if (!theme) root.dataset.theme = system.matches ? 'dark' : 'light';
  });

  document.addEventListener('DOMContentLoaded', () => {
    const byId = id => document.getElementById(id);
    byId('theme').onclick = () => {
      theme = root.dataset.theme = root.dataset.theme === 'dark' ? 'light' : 'dark';
      try { localStorage.setItem('cloneone-theme', theme); } catch {}
    };
    const menu = byId('menu');
    function setMenu(open) {
      menu.setAttribute('aria-expanded', String(open));
      byId('nav').classList.toggle('open', open);
    }
    menu.onclick = () => setMenu(menu.getAttribute('aria-expanded') === 'false');
    document.addEventListener('keydown', event => {
      if (event.key === 'Escape' && menu.getAttribute('aria-expanded') === 'true') {
        setMenu(false);
        menu.focus();
      }
    });
    document.addEventListener('click', event => {
      if (!event.target.closest('header')) setMenu(false);
    });
    if (byId('search')) {
      const cards = [...document.querySelectorAll('[data-search]')];
      const filter = () => {
        const words = byId('search').value.toLowerCase().trim().split(/\s+/);
        const group = byId('group').value;
        let count = 0;
        for (const card of cards) {
          const text = (card.textContent + ' ' + card.dataset.search).toLowerCase();
          card.hidden = Boolean(group && group !== card.dataset.group) || !words.every(w => text.includes(w));
          if (!card.hidden) count++;
        }
        byId('count').textContent = count ? count + (count === 1 ? ' tool' : ' tools') : 'No matches. Try another search or category.';
      };
      byId('search').oninput = byId('group').onchange = filter;
      window.addEventListener('pageshow', filter);
      filter();
    }
    if (byId('copy')) byId('copy').onclick = async () => {
      try {
        await navigator.clipboard.writeText(byId('citation').innerText);
        byId('feedback').textContent = 'Copied';
      } catch {
        const range = document.createRange();
        range.selectNodeContents(byId('citation'));
        window.getSelection().removeAllRanges();
        window.getSelection().addRange(range);
        byId('feedback').textContent = 'Selected for manual copying';
      }
    };
  });
})();
