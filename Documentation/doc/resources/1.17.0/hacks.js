// Number the headings and fill the table of contents requested with \cgalAutoToc.
function generate_autotoc() {
    const autotoc = document.getElementById('autotoc');
    if (!autotoc) return; // no autotoc has been requested

    const toc = document.createElement('ul');
    autotoc.append(toc);

    const indices = [0, 0, 0];
    document.querySelectorAll('h1, h2, h3').forEach(function(heading, i) {
        const level = Number(heading.tagName.charAt(1));
        indices[level-1] += 1;
        indices.fill(0, level);
        heading.prepend(indices.slice(0, level).join('.') + '   ');

        if (!heading.id) {
            heading.id = 'title' + i;
            heading.classList.add('anchor');
        }

        const link = document.createElement('a');
        link.id = 'link' + i;
        link.href = '#' + heading.id;
        link.title = heading.tagName;
        link.textContent = heading.textContent;

        const item = document.createElement('li');
        item.className = 'level' + level;
        item.append(link);
        toc.append(item);
    });
}

// Move the content of the footnotes (\cgalFootnote) to a list at the end of the
// page, and create links to and from that list. Footnotes with the same content
// share the same entry.
function generate_footnotes() {
    const docContent = document.getElementById('doc-content');
    if (!docContent) return;

    const list = document.createElement('ol');
    list.id = 'autoFootnotes0';
    list.className = 'footnotesList';
    docContent.append(list);

    function createLink(className, href, text) {
        const link = document.createElement('a');
        link.className = className;
        link.href = href;
        link.textContent = text;
        return link;
    }

    function superscript(content) {
        const sup = document.createElement('sup');
        sup.append(content);
        return sup;
    }

    const notes = new Map(); // content -> {number, id, backRefs, nbRefs}
    document.querySelectorAll('span.footnote').forEach(function(footnote, i) {
        // the content might be between parentheses
        const html = footnote.innerHTML.replace(/^(?:&nbsp;|\s)*\(([\S\s]+)\)(?:&nbsp;|\s)*$/, '$1');
        footnote.replaceChildren();

        let note = notes.get(html);
        let refId;
        if (!note) {
            refId = 'cite-ref-0-' + i;
            const backRefs = document.createElement('span');
            backRefs.className = 'footnoteBackReferenceGroup';
            backRefs.append(createLink('footnoteBackref', '#' + refId, '^'));

            const content = document.createElement('span');
            content.className = 'footnoteContent';
            content.innerHTML = html;

            const item = document.createElement('li');
            item.id = 'cite-text-0-' + i;
            item.append(backRefs, content);
            list.append(item);

            note = { number: notes.size + 1, id: item.id, backRefs: backRefs, nbRefs: 1 };
            notes.set(html, note);
        } else {
            if (note.nbRefs === 1) { // from "^" to "^ a b"
                const first = note.backRefs.firstElementChild;
                first.replaceChildren(superscript('a'));
                const caret = superscript('^ ');
                caret.className = 'footnoteBackref';
                note.backRefs.prepend(caret);
            }
            refId = note.id.replace('text', 'ref') + '-' + note.nbRefs;
            note.nbRefs += 1;
            const letter = String.fromCharCode(96 + note.nbRefs);
            note.backRefs.append(superscript(createLink('footnoteBackref', '#' + refId, letter)));
        }

        const link = createLink('footnoteLink', '#' + note.id, '[' + note.number + ']');
        link.id = refId;
        link.dir = 'ltr';
        link.title = html;
        footnote.append(superscript(link));
    });
}

// Inside the documentation of a package, replace the global "Topics" node of
// the navigation tree by the topics of the package.
//
// Up to doxygen 1.9.6, this was done by overriding the global gotoNode() of
// navtree.js. Since doxygen 1.10, gotoNode() and its helpers are local to
// initNavTree() and cannot be overridden anymore (the override was silently
// ignored, and the navtree selected/scrolled to wrong nodes). Instead, we now
// adapt the data that navtree.js consumes:
//  - NAVTREE is patched before initNavTree() runs: this listener is registered
//    from <head>, so it runs before the DOMContentLoaded listener that doxygen
//    adds in <body> to call initNavTree();
//  - the breadcrumbs of navtreeindexN.js, which are paths in the global tree
//    ([1, <index of the package in the global topics>, ...]), are turned into
//    paths in the package topics when these scripts are loaded.
document.addEventListener('DOMContentLoaded', function() {
    if (typeof topics === 'undefined' || typeof NAVTREE === 'undefined' ||
        typeof NAVTREEINDEX === 'undefined') {
        return; // not inside the documentation of a package
    }
    NAVTREE[0][2][1][1] = topics[0][1];
    NAVTREE[0][2][1][2] = topics[0][2];

    function fixBreadcrumbs(index) {
        if (index) {
            for (var key in index) {
                var nti = index[key];
                if (Array.isArray(nti) && nti.length > 1 && nti[0] === 1) {
                    nti.splice(1, 1);
                }
            }
        }
        return index;
    }

    // navtreeindexN.js are loaded on demand and define `var NAVTREEINDEXN = {...}`;
    // a setter on window intercepts that assignment.
    for (var i = 0; i < NAVTREEINDEX.length; ++i) {
        (function(name) {
            var value = fixBreadcrumbs(window[name]);
            Object.defineProperty(window, name, {
                configurable: true,
                get: function() { return value; },
                set: function(v) { value = fixBreadcrumbs(v); }
            });
        })('NAVTREEINDEX' + i);
    }
});

(function(){
    if(window.location.href.includes("doc.cgal.org")){
      var url='https://doc.cgal.org/latest/Manual/menu_version.js';
      var script = document.createElement("script"); // Make a script DOM node
      script.src = url; // Set its src to the provided URL
      document.head.appendChild(script);
    }
    else
    {
      var url='../Manual/menu_version.js';
      var script = document.createElement("script"); // Make a script DOM node
      script.src = url; // Set its src to the provided URL
      document.head.appendChild(script);
    }
})();

document.addEventListener('DOMContentLoaded', function() {
    generate_footnotes();
    generate_autotoc();

    // sections of the named parameters
    document.querySelectorAll('.collapsible').forEach(function(button) {
        button.addEventListener('click', function() {
            button.classList.toggle('active');
            const content = button.nextElementSibling;
            content.style.maxHeight = content.style.maxHeight ? null : content.scrollHeight + 'px';
        });
    });
});
