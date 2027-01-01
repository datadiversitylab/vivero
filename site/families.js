// Search and filters for the list of families. Without this file, the page shows
// the whole list

const filters = ["search", "status", "phylum", "ages", "monophyly"];
const rows = Array.from(document.querySelectorAll("#list tr[data-search]"));
// A word is found from its beginning, and "psocidae" does not find Amphipsocidae
const names = rows.map(row => " " + row.dataset.search.toLowerCase());
const field = name => document.getElementById(name);
let limit = 50;

function update() {
  const words = field("search").value.toLowerCase().split(" ").filter(word => word !== "");
  const found = rows.filter((row, i) =>
    words.every(word => names[i].includes(" " + word)) &&
    filters.slice(1).every(name =>
      field(name).value === "" || field(name).value === row.dataset[name]));

  rows.forEach(row => { row.hidden = true; });
  found.slice(0, limit).forEach(row => { row.hidden = false; });
  field("more").hidden = found.length <= limit;
  field("count").textContent = found.length === 0 ? "No families found." :
    "Showing " + Math.min(limit, found.length) + " of " + found.length + " families.";
}

// Other pages link here with a search or a filter, such as families.html?phylum=Mollusca
const address = new URLSearchParams(location.search);
filters.forEach(name => {
  field(name).value = address.get(name) || "";
  field(name).addEventListener("input", () => { limit = 50; update(); });
});
field("more").addEventListener("click", () => { limit += 50; update(); });
update();
