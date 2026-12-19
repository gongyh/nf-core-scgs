(() => {
  const nav = document.getElementById("site-nav");
  const toggle = document.getElementById("nav-toggle");
  const mobile = window.matchMedia("(max-width: 760px)");

  function setNavExpanded(expanded) {
    nav.classList.toggle("mobile-collapsed", !expanded);
    toggle.setAttribute("aria-expanded", String(expanded));
  }

  toggle.hidden = false;
  setNavExpanded(!mobile.matches);
  toggle.addEventListener("click", () => setNavExpanded(toggle.getAttribute("aria-expanded") !== "true"));
  mobile.addEventListener("change", (event) => setNavExpanded(!event.matches));

  const toc = document.getElementById("page-toc");
  if (toc) {
    const links = document.getElementById("toc-links");
    const headings = document.querySelectorAll(".doc-article h2[id], .doc-article h3[id]");
    for (const heading of headings) {
      const li = document.createElement("li");
      li.classList.toggle("subheading", heading.tagName === "H3");
      const link = document.createElement("a");
      link.href = `#${encodeURIComponent(heading.id)}`;
      link.textContent = heading.textContent;
      li.append(link);
      links.append(li);
    }
    toc.hidden = !headings.length;
  }

  const search = document.getElementById("doc-search");
  const input = document.getElementById("search-input");
  const status = document.getElementById("search-status");
  const results = document.getElementById("search-results");
  let indexPromise;
  let searchId = 0;

  function loadIndex() {
    if (!indexPromise) {
      indexPromise = fetch(search.dataset.index)
        .then((response) => {
          if (!response.ok) throw new Error("Search index unavailable");
          return response.json();
        })
        .catch((error) => {
          indexPromise = undefined;
          throw error;
        });
    }
    return indexPromise;
  }

  async function performSearch() {
    const id = ++searchId;
    const query = input.value.trim().toLowerCase();
    results.replaceChildren();
    results.hidden = true;
    status.hidden = !query;
    if (!query) return;
    status.textContent = "Searching…";

    try {
      const index = await loadIndex();
      if (id !== searchId) return;
      const terms = query.split(/\s+/);
      const matches = index
        .map((page) => {
          const title = page.title.toLowerCase();
          const body = page.text.toLowerCase();
          const score = terms.reduce((sum, term) => sum + (title.includes(term) ? 3 : body.includes(term) ? 1 : 0), 0);
          return { page, body, score, matches: terms.every((term) => title.includes(term) || body.includes(term)) };
        })
        .filter((entry) => entry.matches)
        .sort((left, right) => right.score - left.score);
      for (const { page, body } of matches.slice(0, 10)) {
        const li = document.createElement("li");
        const link = document.createElement("a");
        const title = document.createElement("strong");
        const snippet = document.createElement("span");
        link.href = page.url;
        title.textContent = page.title;
        const matchAt = terms.map((term) => body.indexOf(term)).find((position) => position >= 0) ?? 0;
        const start = Math.max(0, matchAt - 35);
        const end = Math.min(start + 155, page.text.length);
        snippet.textContent = `${start ? "…" : ""}${page.text.slice(start, end)}${end < page.text.length ? "…" : ""}`;
        link.append(title, snippet);
        li.append(link);
        results.append(li);
      }
      status.textContent = matches.length ? `${matches.length} matching pages` : "No matching pages";
      results.hidden = !matches.length;
    } catch {
      if (id === searchId) status.textContent = "Search is unavailable. Browse the documentation menu.";
    }
  }

  search.hidden = false;
  input.addEventListener("input", performSearch);
  input.addEventListener("focus", performSearch);
  search.addEventListener("keydown", (event) => {
    if (event.key === "Escape") {
      input.value = "";
      performSearch();
      input.focus();
    }
  });
  document.addEventListener("click", (event) => {
    if (!search.contains(event.target)) {
      searchId++;
      results.hidden = true;
      status.hidden = true;
    }
  });
})();
