// Opens the full figure over the page; without JavaScript the link opens the image
const viewer = document.getElementById('viewer');
if (viewer.showModal) {
  document.querySelectorAll('a.figure').forEach((a) => a.addEventListener('click', (e) => {
    if (e.metaKey || e.ctrlKey || e.shiftKey) return;
    e.preventDefault();
    const title = a.parentElement.querySelector('h3').textContent;
    const img = viewer.querySelector('img');
    img.src = a.href; img.alt = title;
    viewer.querySelector('p').textContent = title;
    viewer.showModal();
  }));
  viewer.addEventListener('click', (e) => { if (e.target.tagName !== 'BUTTON') viewer.close(); });
  viewer.addEventListener('close', () => viewer.querySelector('img').removeAttribute('src'));
}
