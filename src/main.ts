import { createApp } from 'vue';
import './style.css';
import App from './App.vue';
import { useSandbox } from './store/sandbox';

// With ?debug in the URL the app state is exposed in the console as `chemlab` (handy for scripts and tests).
if (import.meta.env.DEV || new URLSearchParams(location.search).has('debug')) {
  (window as unknown as { chemlab: unknown }).chemlab = useSandbox();
}

createApp(App).mount('#app');
