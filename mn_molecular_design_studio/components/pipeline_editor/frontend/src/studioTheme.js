const colors = {
  primaryColor: '--studio-accent',
  backgroundColor: '--studio-background',
  secondaryBackgroundColor: '--studio-field',
  textColor: '--studio-ink',
};

export function applyStudioTheme(theme = {}) {
  const root = document.documentElement;
  root.dataset.studioTheme = theme.base === 'dark' ? 'dark' : 'light';
  for (const [field, property] of Object.entries(colors)) {
    const color = theme[field];
    if (typeof color === 'string' && CSS.supports('color', color)) {
      root.style.setProperty(property, color);
    } else {
      root.style.removeProperty(property);
    }
  }
  const font = theme.font === 'sans serif' ? 'sans-serif' : theme.font;
  if (typeof font === 'string' && CSS.supports('font-family', font)) {
    root.style.setProperty('--studio-font', font);
  } else {
    root.style.removeProperty('--studio-font');
  }
}
