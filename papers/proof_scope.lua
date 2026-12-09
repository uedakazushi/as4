-- Current scope wording for historical local proof inputs.
-- The reviewed JSON records the exact source, replacement and editorial reason.
-- This layer changes prose; it is deliberately separate from layout invariants.
-- Run `texlua papers/proof_scope.lua --check` from the repository root.
if status.kpse_used == 0 then kpse.set_program_name("luatex") end
if not (utilities and utilities.json) then
    dofile(assert(kpse.find_file("lualibs.lua", "lua"), "LuaTeX lualibs is required"))
end
local handle = assert(io.open("papers/proof_scope_rules.json", "rb"))
local data = utilities.json.tolua(handle:read("*a"))
handle:close()
assert(type(data) == "table" and #data > 0, "missing scope rewrite rules")
local rules = {}
for id, entry in ipairs(data) do
    assert(type(entry.reason) == "string" and entry.reason ~= "", "scope rule lacks reason")
    assert(type(entry.old) == "string" and not entry.old:find("\n", 1, true), "scope source is not one line")
    assert(type(entry.new) == "string" and not entry.new:find("\n", 1, true), "scope replacement is not one line")
    rules[#rules + 1] = {id = id, file = entry.path, before = entry.old, after = entry.new}
end

-- These checks preserve literal formula spans and cross-reference keys.
-- They supplement, and do not replace, the mathematical review of scope wording.
local function spans(text, pattern)
    local found = {}
    for token in text:gmatch(pattern) do found[#found + 1] = token end
    return table.concat(found, "\0")
end
local engine = rawget(_G, "as4_proof_rewrite_engine")
if not engine then
    engine = dofile("papers/proof_rewrite.lua")
    _G.as4_proof_rewrite_engine = engine
end
return engine.register({
    name = "scope", rules = rules, priority = 2,
    check_only = arg and arg[1] == "--check",
    check_detail = "; formula spans and reference keys unchanged",
    validate = function(rule, fail)
        local patterns = {"%$[^%$]*%$", "\\ref%b{}", "\\eqref%b{}", "\\label%b{}", "\\cite%b{}"}
        for _, pattern in ipairs(patterns) do
            if spans(rule.before, pattern) ~= spans(rule.after, pattern) then
                fail("formula or reference change in rule " .. rule.id .. " (" .. rule.file .. ")")
            end
        end
    end
})
