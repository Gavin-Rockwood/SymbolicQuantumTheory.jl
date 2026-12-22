import { defineConfig } from 'vitepress'
import { nav, sidebar } from './navigation.mts'

const basePath = (process.env.DOCS_BASE_PATH ?? '').replace(/^\/+|\/+$/g, '')
const base = basePath ? `/${basePath}/` : '/'
const cleanUrls = process.env.DOCS_BASE_PATH === undefined
const archive = `${base}history${cleanUrls ? '' : '.html'}`
const article = (route: string) => cleanUrls ? route : `${route}.html`

export default defineConfig({
  base,
  title: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  description: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  outDir: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  cleanUrls,
  // Documenter processes Markdown before VitePress receives it.
  transformPageData(page) {
    if (page.relativePath !== 'index.md') return
    page.frontmatter = {
      ...page.frontmatter,
      layout: 'home',
      sidebar: false,
      aside: false,
      hero: {
        name: 'SymbolicQuantumTheory.jl',
        text: 'Calculate with quantum states and operators',
        tagline: 'Declare a quantum system in Julia and use its rules to follow a state, compute an observable, or build a Hamiltonian.',
        actions: [
          { theme: 'brand', text: 'Run your first calculation', link: '/guide/' },
          { theme: 'alt', text: 'Browse worked examples', link: '/examples/' },
        ],
      },
      features: [
        {
          title: 'Declare systems',
          details: 'Attach actions and properties to operators and compute on labeled states.',
          link: article('/guide/quantum'),
          linkText: 'Declare a quantum algebra',
        },
        {
          title: 'Change Hamiltonian frames',
          details: 'Use a generator to transform observables and track the extra term in a moving frame.',
          link: article('/guide/frames'),
          linkText: 'Work through a frame change',
        },
        {
          title: 'Model interacting modes',
          details: 'Follow bosons along a lattice and check the transition amplitudes against a matrix.',
          link: article('/examples/lattice-hopping'),
          linkText: 'Calculate hopping amplitudes',
        },
      ],
    }
  },
  markdown: {
    math: true,
    theme: { light: 'github-light', dark: 'github-dark' },
    config(md) {
      const renderLink = md.renderer.rules.link_open!
      md.renderer.rules.link_open = (tokens, index, options, env, renderer) => {
        const link = tokens[index]
        const href = link.attrGet('href')
        // Documenter validates these files. Keep them as static links.
        if (href?.startsWith('/reference/') || href?.startsWith('/V1/')) {
          link.attrSet('href', base + href.slice(1))
          link.attrSet('target', '_self')
          return renderer.renderToken(tokens, index, options)
        }
        return renderLink(tokens, index, options, env, renderer)
      }
    },
  },
  themeConfig: {
    outline: [2, 3],
    search: { provider: 'local', options: { detailedView: true } },
    nav,
    sidebar,
    socialLinks: [{ icon: 'github', link: 'REPLACE_ME_DOCUMENTER_VITEPRESS' }],
    footer: { message: `<a href="${archive}">V1 archive</a>` },
  },
})
