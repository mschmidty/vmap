import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

// GitHub Pages deployment sets SITE_URL and BASE_PATH in CI.
// Local dev defaults to root ("/").
const site = process.env.SITE_URL || 'https://mschmidty.github.io';
const base = process.env.BASE_PATH || '/';

export default defineConfig({
  site,
  base,
  markdown: {
    remarkPlugins: [remarkMath],
    rehypePlugins: [rehypeKatex],
  },
  integrations: [
    starlight({
      title: 'vmap Docs',
      description:
        'Western US 30 m Vegetation Attribute Mapping — Architecture, Spatial Validation & Technical Explainers',
      customCss: ['./src/styles/custom.css'],
      components: {
        SiteTitle: './src/components/SiteTitle.astro',
      },
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/mschmidty/vmap',
        },
      ],
      head: [
        {
          tag: 'link',
          attrs: { rel: 'preconnect', href: 'https://fonts.googleapis.com' },
        },
        {
          tag: 'link',
          attrs: {
            rel: 'preconnect',
            href: 'https://fonts.gstatic.com',
            crossorigin: '',
          },
        },
        {
          tag: 'link',
          attrs: {
            rel: 'stylesheet',
            href: 'https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500&display=swap',
          },
        },
        // Default first-time visitors to Stripe's crisp light theme while preserving explicit user toggle choice
        {
          tag: 'script',
          content: `if (!localStorage.getItem('starlight-theme')) { document.documentElement.dataset.theme = 'light'; }`,
        },
      ],
      expressiveCode: {
        themes: ['github-dark-dimmed'],
        styleOverrides: {
          borderRadius: '10px',
          borderColor: 'rgba(148, 163, 184, 0.18)',
          codeBackground: '#0a2540',
          frames: {
            editorTabBarBackground: '#102e4d',
            terminalTitlebarBackground: '#102e4d',
            frameBoxShadowCssValue: '0 8px 24px -10px rgba(10, 37, 64, 0.28)',
          },
        },
      },
      sidebar: [
        {
          label: 'Get Started',
          items: [{ label: 'Documentation Home', slug: 'index' }],
        },
        {
          label: 'Architecture & Workflow',
          autogenerate: { directory: 'architecture' },
        },
        {
          label: 'Results & Validation',
          autogenerate: { directory: 'results' },
        },
        {
          label: 'Technical Explainers',
          autogenerate: { directory: 'explainers' },
        },
      ],
    }),
  ],
});
