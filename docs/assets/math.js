// author: Jan Machacek, jan-machacek@outlook.com
// 22.12.2026, J. Machacek - Render the equations with the local copy of MathJax
window.MathJax = {
  tex: {inlineMath: [["\\(", "\\)"]], displayMath: [["\\[", "\\]"]], tags: "ams"},
  options: {ignoreHtmlClass: ".*|", processHtmlClass: "arithmatex"}
};
