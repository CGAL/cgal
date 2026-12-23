// Substring search for the search box of doxygen, which by default only finds the
// names starting with the typed text.
//
// Doxygen splits its index in one file per first letter. Here, all the files of the
// selected category are loaded and filtered, and the result is displayed by the
// createResults() function of doxygen.
//  - The query is split at spaces, all the parts must match, in any order.
//  - Order of the results: exact match, prefix, start of a word, anywhere.
//  - Queries of one character keep the original behavior.
//
// This relies on internals of doxygen's search.js: check it when upgrading doxygen.
document.addEventListener('DOMContentLoaded', function() {
    if (typeof searchBox === 'undefined' || typeof createResults === 'undefined' ||
        typeof indexSectionsWithContent === 'undefined') {
        return; // no client-side search on this page
    }
    const MIN_LENGTH = 2;
    const MAX_RESULTS = 100;
    const sections = {}; // section index -> Promise of an array of entries
    const originalSearch = searchBox.Search;

    // "point_5f3_42" -> "point_3" (the last number is a counter)
    function decodeId(id) {
        return id.replace(/_\d+$/, '')
                 .replace(/_([0-9a-f]{2})/g, (m, hex) => String.fromCharCode(parseInt(hex, 16)));
    }

    function makeEntry(item) {
        const name = decodeId(item[0]);
        // the displayed name has the original case, needed to split CamelCase
        const shown = item[1][0];
        const cased = shown.toLowerCase() === name ? shown : name;
        const words = cased.replace(/([a-z0-9])([A-Z])/g, '$1\u0000$2')
                           .replace(/([A-Z])([A-Z][a-z])/g, '$1\u0000$2').toLowerCase();
        return { name: name, words: words, item: item };
    }

    function loadSection(section) {
        if (!sections[section]) {
            const entries = [];
            const files = Array.from(indexSectionsWithContent[section], (c, i) =>
                searchBox.resultsPath + indexSectionNames[section] + '_' + i.toString(16) + '.js');
            sections[section] = Promise.all(files.map(url => new Promise(resolve => {
                const script = document.createElement('script');
                script.src = url;
                script.async = false;
                // each file defines the global `searchData`; the load event is
                // fired right after the execution of the script
                script.onload = function() {
                    for (const item of window.searchData) entries.push(makeEntry(item));
                    script.remove();
                    resolve();
                };
                script.onerror = function() { script.remove(); resolve(); };
                document.head.appendChild(script);
            }))).then(() => entries);
        }
        return sections[section];
    }

    function escapeRegExp(s) { return s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'); }

    // Lower is better, -1 if there is no match.
    function score(entry, query, parts) {
        const name = entry.name.replace(/_/g, ' ');
        if (!parts.every(p => p.plain.test(entry.name))) return -1;
        if (name === query) return 0;
        if (name.startsWith(query)) return 1;
        if (parts.every(p => p.wordStart.test(entry.words))) return 2;
        return 3;
    }

    function find(entries, value) {
        const query = value.toLowerCase().trim().replace(/[_ ]+/g, ' ');
        const parts = value.toLowerCase().trim().split(/ +/).map(p => {
            const e = escapeRegExp(p);
            return { plain: new RegExp(e), wordStart: new RegExp('(^|[^a-z0-9])' + e) };
        });
        const matches = [];
        for (const entry of entries) {
            const s = score(entry, query, parts);
            if (s >= 0) matches.push({ score: s, entry: entry });
        }
        matches.sort((a, b) => a.score - b.score ||
                               a.entry.name.length - b.entry.name.length ||
                               (a.entry.name < b.entry.name ? -1 : 1));
        // Titles are indexed once per word ("A B C", "B C", "C"): keep each target once.
        const seen = new Set();
        const results = [];
        for (const m of matches) {
            const [shown, ...targets] = m.entry.item[1];
            const fresh = targets.filter(t => !seen.has(t[0]));
            if (fresh.length === 0) continue;
            fresh.forEach(t => seen.add(t[0]));
            results.push([m.entry.item[0], [shown, ...fresh]]);
        }
        return results;
    }

    function show(results) {
        const section = searchBox.searchIndex;
        const letters = indexSectionsWithContent[section];
        window.searchData = results.slice(0, MAX_RESULTS);
        // With an empty list of letters, the original function loads no file: it
        // displays searchData and opens the popup, but hides all the entries.
        indexSectionsWithContent[section] = '';
        try {
            originalSearch.call(searchBox);
        } finally {
            indexSectionsWithContent[section] = letters;
        }
        document.querySelectorAll('#SRResults .SRResult').forEach(row => { row.style.display = 'block'; });
        document.getElementById('NoMatches').style.display = results.length ? 'none' : 'block';
        if (results.length > MAX_RESULTS) {
            const more = document.createElement('div');
            more.className = 'SRStatus';
            more.textContent = (results.length - MAX_RESULTS) + ' more matches, please refine';
            document.getElementById('SRResults').appendChild(more);
        }
    }

    searchBox.Search = function() {
        const value = this.DOMSearchField().value.trim();
        if (value.length < MIN_LENGTH) {
            return originalSearch.call(this);
        }
        const section = this.searchIndex;
        loadSection(section).then(entries => {
            // ignore outdated requests
            if (this.searchIndex === section && this.DOMSearchField().value.trim() === value) {
                show(find(entries, value));
            }
        });
    };

    searchBox.DOMSearchField().addEventListener('focus', () => loadSection(searchBox.searchIndex));
});
