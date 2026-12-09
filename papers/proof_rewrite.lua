-- Shared reader for explicit, separately reviewed proof-input rewrites.
-- This engine checks source identity, disjoint ranges and exactly-once use.
-- The caller supplies its own content validator: layout and scope are distinct.
-- Run `texlua papers/proof_rewrite.lua --check` for both layers and overlap checks.
local engine = {}
local registered, ranges = {}, {}

local function split_lines(s)
    local result = {}
    for line in (s .. "\n"):gmatch("(.-)\n") do
        result[#result + 1] = line:gsub("%s+$", "")
    end
    return result
end

function engine.register(options)
    local label = "AS4 proof " .. options.name
    local function fail(message) error(label .. ": " .. message, 0) end
    if registered[options.name] then fail("layer registered more than once") end
    registered[options.name] = true
    local files, rule_count, file_count = {}, 0, 0
    for _, rule in ipairs(options.rules) do
        rule_count = rule_count + 1
        if type(rule.file) ~= "string" or not rule.file:match("^research/proofs/[%w_%-]+%.tex$") then
            fail("invalid proof source path in rule " .. rule.id)
        end
        if type(rule.before) ~= "string" or rule.before == "" or type(rule.after) ~= "string" then
            fail("invalid source or replacement in rule " .. rule.id)
        end
        if options.validate then options.validate(rule, fail) end
        if not files[rule.file] then
            local handle = assert(io.open(rule.file, "rb"), "missing rewrite source " .. rule.file)
            files[rule.file] = {text = handle:read("*a"), by_first = {}, rules = {}}
            handle:close()
            file_count = file_count + 1
        end
        local file = files[rule.file]
        rule.lines = split_lines(rule.before)
        local first, last = file.text:find(rule.before, 1, true)
        if not first or file.text:find(rule.before, last + 1, true) then
            fail("source block missing or repeated for rule " .. rule.id .. " (" .. rule.file .. ")")
        end
        local first_line, occurrences = rule.lines[1], 0
        for _, line in ipairs(split_lines(file.text)) do
            if line == first_line then occurrences = occurrences + 1 end
        end
        if occurrences ~= 1 or file.by_first[first_line] then
            fail("ambiguous first line for rule " .. rule.id .. " (" .. rule.file .. ")")
        end
        ranges[rule.file] = ranges[rule.file] or {}
        for _, prior in ipairs(ranges[rule.file]) do
            if first <= prior.last and prior.first <= last then
                fail("overlapping source blocks: " .. options.name .. "/" .. rule.id ..
                    " and " .. prior.name .. "/" .. prior.id .. " (" .. rule.file .. ")")
            end
        end
        ranges[rule.file][#ranges[rule.file] + 1] = {
            first = first, last = last, name = options.name, id = rule.id}
        file.by_first[first_line] = rule
        file.rules[#file.rules + 1] = rule
        rule.used = 0
    end
    if options.check_only then
        io.write(string.format("PASS: %d %s rules in %d proof sources; source blocks unique%s.\n",
            rule_count, options.name, file_count, options.check_detail or ""))
        return {}
    end

    local active
    local function rewrite(line)
        local filename = (status.filename or ""):gsub("\\", "/")
        local name = filename:match("(research/proofs/[^/]+%.tex)$")
        local file = name and files[name]
        if not file then
            if active then fail("input changed within rule " .. active.rule.id) end
            return line
        end
        file.visited = true
        local content = line:gsub("%s+$", "")
        if active then
            if name ~= active.rule.file or content ~= active.rule.lines[active.next] then
                fail("unexpected source line while applying rule " .. active.rule.id)
            end
            active.next = active.next + 1
            if active.next > #active.rule.lines then active = nil end
            -- An empty line would end a TeX paragraph, including display math.
            return "%"
        end
        local rule = file.by_first[content]
        if not rule then return line end
        rule.used = rule.used + 1
        if rule.used ~= 1 then fail("rule applied more than once: " .. rule.id) end
        if #rule.lines > 1 then active = {rule = rule, next = 2} end
        return (rule.after:gsub("\n", " "))
    end
    -- Both layers must precede LuaTeX-ja's Japanese end-line marker callback.
    luatexbase.add_to_callback("process_input_buffer", rewrite,
        "as4.proof-" .. options.name, options.priority)
    local finished = false
    return {
        finish = function()
            if finished then fail("end-of-document check repeated") end
            finished = true
            if active then fail("unfinished rule " .. active.rule.id) end
            local used, visited = 0, 0
            for name, file in pairs(files) do
                if file.visited then
                    visited = visited + 1
                    for _, rule in ipairs(file.rules) do
                        if rule.used ~= 1 then fail("rule not applied: " .. rule.id .. " (" .. name .. ")") end
                        used = used + 1
                    end
                end
            end
            texio.write_nl("term and log", string.format(
                "%s: %d rules applied exactly once in %d input files.", label, used, visited))
        end
    }
end

if arg and arg[1] == "--check" and (arg[0] or ""):match("proof_rewrite%.lua$") then
    _G.as4_proof_rewrite_engine = engine
    dofile("papers/proof_layout.lua")
    dofile("papers/proof_scope.lua")
    io.write("PASS: layout and scope source ranges are disjoint.\n")
end
return engine
