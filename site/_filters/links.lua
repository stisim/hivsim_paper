-- Links between the repo's files work on GitHub. On the site, only some files are pages: the site's own pages
-- (site/*.qmd), the docs (docs/**/*.md, but not docs/archive/) and each analysis's README and SUMMARY, which are
-- rendered in place through the symlinks site/docs and site/analyses (scripts/build.py lists them in _quarto.yml).
-- A link to one of those stays as it is (Quarto turns .md into .html); a link to a folder with a SUMMARY.md or
-- README.md goes to that page; a link to anything else in the repo (code, data, a figure, a doc not on the site)
-- goes to the file on GitHub. A file name in code (`common/transmission.py`) that exists in the repo, next to the
-- page or from the repo's root, links the same way.

local repo_url = 'https://github.com/stisim/hivsim_paper/'
local branch = 'main'

local function split(path)
  local parts = {}
  for part in path:gmatch('[^/]+') do
    if part == '..' then
      if #parts > 0 and parts[#parts] ~= '..' then table.remove(parts) else table.insert(parts, part) end
    elseif part ~= '.' then
      table.insert(parts, part)
    end
  end
  return parts
end

local function normalize(path)
  return table.concat(split(path), '/')
end

local project = quarto.project.directory
local repo = pandoc.path.directory(project)

local function exists(path)
  local file = io.open(path, 'r')
  if file then file:close() end
  return file ~= nil
end

local function is_folder(path)
  return pcall(pandoc.system.list_directory, path)
end

-- The page's path in the repo (docs/x.md, analyses/NN/SUMMARY.md or site/x.qmd), whether Quarto gives it through the symlink or not
local function page_in_repo()
  local input = quarto.doc.input_file
  local rel = pandoc.path.make_relative(input, project)
  if rel:sub(1, 2) ~= '..' then
    if rel:match('^docs/') or rel:match('^analyses/') then return rel end
    return 'site/' .. rel
  end
  return pandoc.path.make_relative(input, repo)
end

local function on_site(path) -- A repo path that is a page of the site
  if path:match('^site/.*%.qmd$') then return true end
  if path:match('^docs/.*%.md$') and not path:match('^docs/archive/') then return true end
  if path:match('^analyses/[^/]+/SUMMARY%.md$') or path:match('^analyses/[^/]+/README%.md$') then return true end
  return false
end

local function github(path)
  local kind = is_folder(repo .. '/' .. path) and 'tree' or 'blob'
  return repo_url .. kind .. '/' .. branch .. '/' .. path
end

-- A relative link from the page (repo path `from`) to repo path `to`, both on the site
local function relative(from, to)
  local function site_path(p) return p:match('^site/(.*)$') or p end
  local a, b = split(pandoc.path.directory(site_path(from))), split(site_path(to))
  local i = 1
  while i <= #a and i <= #b and a[i] == b[i] do i = i + 1 end
  local out = {}
  for _ = i, #a do table.insert(out, '..') end
  for j = i, #b do table.insert(out, b[j]) end
  return table.concat(out, '/')
end

-- Where a repo path should point from this page: a page of the site, or GitHub; nil if it isn't in the repo
local function resolve(page, path)
  local full = repo .. '/' .. path
  if path:match('%.q?md$') and on_site(path) and exists(full) then return relative(page, path) end
  if path:match('^site/') and not path:match('%.q?md$') and exists(full) and not is_folder(full) then return relative(page, path) end -- A file of the site's own (the explorer's copy)
  if path ~= '' and is_folder(full) then
    for _, name in ipairs({'SUMMARY.md', 'index.qmd', 'README.md'}) do
      local inner = (path:match('^site/') and path or path) .. '/' .. name
      if on_site(inner) and exists(repo .. '/' .. inner) then return relative(page, inner) end
    end
    return github(path)
  end
  if path ~= '' and exists(full) then return github(path) end
  return nil
end

function Link(link)
  if link.classes:includes('file-link') then return nil end -- Made from code by the pass before
  link.content = link.content:walk({Link = function(inner) -- A file name inside a link stays plain code
    if inner.classes:includes('file-link') then return inner.content end
  end})
  local target = link.target
  if target:match('^%a[%w+.-]*:') or target:match('^[#/]') or target == '' then return nil end -- A URL, an anchor, or a path from the root
  local path, anchor = target:match('^([^#]*)(.*)$')
  local page = page_in_repo()
  local in_repo = normalize(pandoc.path.directory(page) .. '/' .. path)
  if in_repo:sub(1, 2) == '..' then return nil end
  local new = resolve(page, in_repo)
  if new == nil then return nil end
  if new:match('^https://') then
    link.target = new
  else
    link.target = new .. anchor
  end
  return link
end

function Code(code)
  local name = code.text
  if name:match('[%s*<>{}$`|]') or name:match('^%.') or name:match('^/') then return nil end
  if not (name:match('%.%w+$') or name:match('/$')) then return nil end
  local page = page_in_repo()
  for _, base in ipairs({pandoc.path.directory(page), ''}) do
    local in_repo = normalize((base ~= '' and (base .. '/') or '') .. name)
    if in_repo:sub(1, 2) ~= '..' and in_repo ~= '' then
      local new = resolve(page, in_repo)
      if new then return pandoc.Link({code}, new, '', pandoc.Attr('', {'file-link'})) end
    end
  end
  return nil
end

return {{Code = Code}, {Link = Link}}
