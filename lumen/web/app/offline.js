// Keep a copy of the program so that Lumen also works without a network. Some hosts and private windows refuse, which is fine.
if ('serviceWorker' in navigator && isSecureContext && !new URLSearchParams(location.search).has('draw')) navigator.serviceWorker.register('sw.js').catch(() => {});
