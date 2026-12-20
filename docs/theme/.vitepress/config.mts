import { defineConfig } from 'vitepress'

export default defineConfig({
  base: '/',
  title: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  description: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  outDir: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  cleanUrls: true,
  // Documenter validates notebook files before VitePress copies them as public assets.
  ignoreDeadLinks: [/^\/reference\/examples\/[^/]+\.ipynb$/],
  transformPageData(page) {
    if (page.relativePath !== 'index.md') return
    page.frontmatter = {
      ...page.frontmatter,
      layout: 'home',
      hero: {
        name: 'SymbolicQuantumTheory.jl',
        text: 'Symbolic spaces, maps, and quantum states',
        tagline: 'Declare the mathematics of a quantum system in Julia, then work with its expressions, measurements, and matrices.',
        actions: [
          { theme: 'brand', text: 'Read the guide', link: '/guide/core' },
          { theme: 'alt', text: 'Browse notebooks', link: '/notebooks' },
        ],
      },
      features: [
        { title: 'Build expressions from spaces and maps', details: 'Compose typed maps and apply local equations and assumptions.' },
        { title: 'Declare quantum systems', details: 'Describe state families and operator actions and compute projection probabilities.' },
        { title: 'Work in finite bases', details: 'Convert coordinates, build operator matrices, and select finite projections.' },
      ],
    }
  },
  markdown: {
    math: true,
    theme: { light: 'github-light', dark: 'github-dark' },
  },
  themeConfig: {
    outline: [2, 3],
    search: { provider: 'local', options: { detailedView: true } },
    nav: [
      { text: 'Start', link: '/guide/core' },
      { text: 'Usage Guide', items: [
        { text: 'Spaces and maps', link: '/guide/core' },
        { text: 'Expressions and algebras', link: '/guide/quantum' },
        { text: 'Measurements', link: '/guide/measurements' },
        { text: 'Finite representations', link: '/guide/representations' },
        { text: 'Diagrams', link: '/guide/diagrams' },
      ] },
      { text: 'Notebooks', link: '/notebooks' },
      { text: 'V1 Archive', link: '/history' },
    ],
    sidebar: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
    socialLinks: [{ icon: 'github', link: 'REPLACE_ME_DOCUMENTER_VITEPRESS' }],
    footer: { message: 'Built with Julia, Documenter, and VitePress.' },
  },
})
