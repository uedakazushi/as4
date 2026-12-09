-- Insert display breaks while TeX reads the two byte-pinned XY proofs.
-- The tag and every mathematical coefficient stay in the archived input.
local counts_table = false
local function layout(line)
    local content = line:match("^%s*(.-)%s*$")
    if content == [[\begin{array}{c|c}]] then
        counts_table = true
        return [[\begin{gathered}]] .. line
    elseif counts_table then
        if content == [[\qquad]] then
            return [[\\]]
        elseif content == [[\begin{split}]] then
            return [[\begin{aligned}]]
        elseif content == [[\end{split}]] then
            counts_table = false
            return [[\end{aligned}\end{gathered}]]
        end
    elseif content:find("(2T+1)(5T-18)(T-1)", 1, true) == 1 then
        return [[\begin{aligned}&]] .. line .. [[\\]]
    elseif content == "(T^2-4T+16)(180T^2-1416T+2809)" then
        return [[&\quad{}\cdot]] .. line .. [[\\]]
    elseif content == "(65T^4-793T^3+3508T^2-6622T+4470)=0" then
        return [[&\quad{}\cdot]] .. line .. [[\end{aligned}]]
    end
    return line
end

luatexbase.add_to_callback("process_input_buffer", layout, "as4.xy-one-displays")
