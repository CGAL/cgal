(function() {
  'use strict';

  var url_re =  /(cgal\.geometryfactory\.com\/CGAL\/doc\/|doc\.cgal\.org\/)(main|latest|(\d\.\d+|\d\.\d+\.\d+)(-beta\d)?)\//;
  var url_local =  /.*\/doc_output\//;
  var current_version_local = 'main'
  var all_versions = [
    'main',
    'latest',
    '6.3-beta1',
    '6.2.1',
    '6.1.3',
    '6.0.3',
    '5.6.3',
    '5.5.5',
    '5.4.5',
    '5.3.2',
    '5.2.4',
    '5.1.5',
    '5.0.4',
    '4.14.3',
    '4.13.2',
    '4.12.2',
    '4.11.3',
    '4.10.2',
    '4.9.1',
    '4.8.2',
    '4.7',
    '4.6.3',
    '4.5.2',
    '4.4',
    '4.3'
];

  function build_select(current_version) {
    if( current_version == 'main') {
      let top_elt = document.getElementById("top");

      let first_element = top_elt.childNodes[0];
      let new_div = document.createElement("p");
      new_div.innerHTML = '⚠️ This documentation corresponds to the <a style="font-family: monospace;" href="https://github.com/CGAL/cgal/tree/main">main</a> development branch of CGAL. It might diverge from the official releases.';
      new_div.style.cssText = "background-color: #ff9800; margin: 1ex auto 1ex 1em; padding: 1ex; border-radius: 1ex; display: inline-block;"
      let OK = top_elt.insertBefore(new_div, first_element);
    }
    var select = document.createElement('select');
    var versions = all_versions.includes(current_version) ? all_versions
                                                          : all_versions.concat(current_version);
    versions.forEach(function(version) {
      var selected = (version == current_version);
      select.add(new Option(version, version, selected, selected));
    });
    select.addEventListener('change', on_switch);
    return select;
  }

  function patch_url(url, new_version) {
    var host = window.location.hostname;
    if(host === "doc.cgal.org" || host === "cgal.geometryfactory.com"){
      return url.replace(url_re, 'doc.cgal.org/' + new_version + '/');
    }
    else{
      return url.replace(url_local, 'https://doc.cgal.org/' + new_version + '/');
    }
  }

  function on_switch() {
    // not `this.value`, so that the new URL does not depend on text from the DOM
    var selected = all_versions[this.selectedIndex];
    if (!selected) return; // version of the current page, not in all_versions
    var url = window.location.href,
        new_url = patch_url(url, selected);
    if (new_url != url) {
      window.location.href = new_url;
    }
  }

  function init() {
      var motherNode=document.querySelector('#back-nav ul');
      var node = document.createElement("LI");
      var spanNode = document.createElement("SPAN");
      var titleNode =document.createTextNode("CGAL Version: ");
      var textNode = document.createTextNode("x.y");
      spanNode.setAttribute("class", "version_menu");
      spanNode.appendChild(textNode);
      node.appendChild(titleNode);
      node.appendChild(spanNode);
      motherNode.insertBefore(node, motherNode.firstChild);
      document.getElementById('back-nav').style.paddingTop = '0';
      document.getElementById('back-nav').style.paddingBottom = '0';
      var match = url_re.exec(window.location.href);
      if (match) {
        var version = match[2];
        var select = build_select(version);
        spanNode.replaceChildren(select);
      }
      else {
        match = url_local.exec(window.location.href);
        if (match) {
          var version = current_version_local;
          var select = build_select(version);
          spanNode.replaceChildren(select);
        }
     }
  }

  // This script is loaded dynamically by hacks.js, possibly after DOMContentLoaded.
  // It must not rely on any library: on doc.cgal.org, the pages of all versions
  // of the documentation load the one of the latest release.
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', init);
  } else {
    init();
  }
})();
