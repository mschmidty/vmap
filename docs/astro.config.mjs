import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

// GitHub Pages deployment can set SITE_URL and BASE_PATH in CI.
// Local dev defaults to root ("/").
const site = process.env.SITE_URL || 'https://example.github.io';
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
      title: 'vmap',
      description: 'Western US Vegetation Attribute Mapping — Architecture, Results & Technical Explainers',
      customCss: ['./src/styles/custom.css'],
      sidebar: [
        {
          label: 'Overview',
          items: [{ label: 'Introduction', slug: 'index' }],
        },
        {
          label: 'Architecture & Workflow',
          autogenerate: { directory: 'architecture' },
        },
        {
          label: 'Results & Reports',
          autogenerate: { directory: 'results' },
        },
        {
          label: 'Explainers',
          autogenerate: { directory: 'explainers' },
        },
      ],
    }),
  ],
});
