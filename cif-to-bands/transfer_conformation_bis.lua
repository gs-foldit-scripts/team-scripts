-- Transfer a protein conformation between Foldit puzzles with Bands in Space.
--
-- Workflow:
--   1. In the source puzzle, choose coverage and press Export / Recalc.
--   2. Copy the generated Bands data text.
--   3. In the target puzzle, run this script, paste the text, press Restore.
--
-- No permanent bands are made during export. Six temporary BiS probes recover
-- atom coordinates in a stable residue-defined frame. Restore ranks sidechains
-- by their deviation from the saved endpoints after C-alpha alignment. Near-identical
-- sequences are globally aligned, so small insertions/deletions are remapped.
-- Restore fits all saved targets to selected C-alpha atoms, or automatically
-- samples a group and removes distance-inconsistent anchors before fitting.

local VERSION = "0.8.1"

local CA_ATOM = 2
local BACKBONE_STRENGTH = 3.0
local SIDECHAIN_STRENGTH = 0.6
local GOAL_LENGTH = 0.0
local RHO_SHIFT = 0.001 -- common rigid translation; Foldit rejects rho == 0
local PI = math.pi
local TWO_PI = 2.0 * PI

local DEFAULT_CA_PERCENT = 100
local DEFAULT_SIDECHAIN_PERCENT = 5
local DEFAULT_RESTORE_SIDECHAIN_PERCENT = 30
local DEFAULT_BANDS_PER_SIDECHAIN = 1
local MAX_BANDS_PER_SIDECHAIN = 10 -- Trp has ten sidechain heavy atoms.
local DEFAULT_FULL_BACKBONE = false
local DEFAULT_EXCLUDE_SELECTED = false
local DEFAULT_SELECTED_ONLY = false
local DEFAULT_ALIGN_SELECTED = false
local MIN_ALIGNMENT_IDENTITY = 0.80
local AUTO_CA_SAMPLE = 30
local AUTO_PAIR_TOLERANCE = 1.0 -- A; floor for the adaptive median-distance cutoff
local AUTO_MAX_REMOVE_FRACTION = 0.40
local AUTO_MIN_PRUNE_SAMPLE = 6

-- Highest heavy-atom index for a normal, non-C-terminal residue in Foldit.
-- structure.GetAtomCount also includes hydrogens, so it cannot be used as the
-- upper bound for sidechain anchors.
local HEAVY_MIDCHAIN = {
    A = 5, R = 11, N = 8, D = 8, C = 6,
    Q = 9, E = 9, G = 4, H = 10, I = 8,
    L = 8, K = 9, M = 8, F = 11, P = 7,
    S = 6, T = 7, W = 14, Y = 12, V = 7,
}

-- Approximate sidechain torsion counts. These are used only for ranking a
-- limited sidechain budget; rotamer.GetCount is included when available.
local CHI_COUNT = {
    A = 0, R = 4, N = 2, D = 2, C = 1,
    Q = 3, E = 3, G = 0, H = 2, I = 2,
    L = 2, K = 4, M = 3, F = 2, P = 1,
    S = 1, T = 1, W = 2, Y = 2, V = 1,
}

local THREE_TO_ONE = {
    ALA = "A", ARG = "R", ASN = "N", ASP = "D", CYS = "C",
    GLN = "Q", GLU = "E", GLY = "G", HIS = "H", ILE = "I",
    LEU = "L", LYS = "K", MET = "M", PHE = "F", PRO = "P",
    SER = "S", THR = "T", TRP = "W", TYR = "Y", VAL = "V",
}

local DIRECTIONS = {
    { key = "xp", theta = PI / 2.0, phi = 0.0 },
    { key = "xm", theta = PI / 2.0, phi = PI },
    { key = "yp", theta = PI / 2.0, phi = PI / 2.0 },
    { key = "ym", theta = PI / 2.0, phi = 3.0 * PI / 2.0 },
    { key = "zp", theta = 0.0,      phi = 0.0 },
    { key = "zm", theta = PI,       phi = 0.0 },
}

local function printf(fmt, ...)
    print(string.format(fmt, ...))
end

local function safe_call(fn, ...)
    if fn == nil then return nil end
    local ok, value = pcall(fn, ...)
    if not ok then return nil end
    return value
end

local function safe_number(fn, ...)
    return tonumber(safe_call(fn, ...))
end

local function clamp(value, low, high)
    if value < low then return low end
    if value > high then return high end
    return value
end

local function round_int(value)
    return math.floor((tonumber(value) or 0) + 0.5)
end

local function finite_number(value)
    local n = tonumber(value)
    if n == nil or n ~= n or math.abs(n) >= 1.0e100 then return nil end
    return n
end

local function integer_value(value)
    local n = finite_number(value)
    if n == nil then return nil end
    local i = math.floor(n + 0.5)
    if math.abs(n - i) > 1.0e-7 then return nil end
    return i
end

local function atan2(y, x)
    if math.atan2 then return math.atan2(y, x) end
    if x > 0 then return math.atan(y / x) end
    if x < 0 and y >= 0 then return math.atan(y / x) + PI end
    if x < 0 and y < 0 then return math.atan(y / x) - PI end
    if x == 0 and y > 0 then return PI / 2.0 end
    if x == 0 and y < 0 then return -PI / 2.0 end
    return 0.0
end

local function normalize_phi(phi)
    local normalized = phi % TWO_PI
    -- Decimal serialization can round a value just below 2π slightly above
    -- Foldit's strict band.Add limit. Treat the tiny wrapped angle as zero.
    if normalized <= 1.0e-12 or TWO_PI - normalized <= 1.0e-12 then
        return 0.0
    end
    return normalized
end

local function normalize_aa(value)
    local text = tostring(value or "?"):upper()
    local one = THREE_TO_ONE[text] or text
    if #one == 0 then return "?" end
    return one:sub(1, 1)
end

local function amino_acid(segment)
    return normalize_aa(safe_call(structure and structure.GetAminoAcid, segment))
end

local function atom_count(segment)
    local count = safe_number(structure and structure.GetAtomCount, segment)
    if count == nil then return 0 end
    return math.max(0, math.floor(count))
end

local function secondary_structure(segment)
    return tostring(safe_call(structure and structure.GetSecondaryStructure, segment) or "?")
end

local function ca_distance(a, b)
    return safe_number(structure and structure.GetDistance, a, b)
end

local function band_count()
    local count = safe_number(band and band.GetCount)
    if count == nil or count < 0 then return nil end
    return math.floor(count)
end

-- Deletes only bands appended after base. Existing user bands are never touched.
local function cleanup_tail(base)
    if type(base) ~= "number" or base < 0 or not band or not band.Delete then return false end
    local count = band_count()
    if count == nil or count < base then return false end
    for id = count, base + 1, -1 do
        pcall(band.Delete, id)
    end
    return band_count() == base
end

local function set_undo(enabled)
    if undo and undo.SetUndo then pcall(undo.SetUndo, enabled) end
end

local function require_api()
    local missing = {}
    local function need(name, fn)
        if fn == nil then missing[#missing + 1] = name end
    end

    need("structure.GetCount", structure and structure.GetCount)
    need("structure.GetDistance", structure and structure.GetDistance)
    need("structure.GetAminoAcid", structure and structure.GetAminoAcid)
    need("structure.GetAtomCount", structure and structure.GetAtomCount)
    need("structure.GetSecondaryStructure", structure and structure.GetSecondaryStructure)
    need("band.Add", band and band.Add)
    need("band.AddToBandEndpoint", band and band.AddToBandEndpoint)
    need("band.GetCount", band and band.GetCount)
    need("band.GetLength", band and band.GetLength)
    need("band.GetAtomBase", band and band.GetAtomBase)
    need("band.SetStrength", band and band.SetStrength)
    need("band.SetGoalLength", band and band.SetGoalLength)
    need("band.Delete", band and band.Delete)

    if #missing > 0 then
        print("Missing required Foldit API: " .. table.concat(missing, ", "))
        return false
    end
    return true
end

local function protein_candidates(segment_count)
    local result = {}
    for segment = 1, segment_count do
        if secondary_structure(segment) ~= "M" and atom_count(segment) >= CA_ATOM then
            result[#result + 1] = segment
        end
    end
    return result
end

local function candidate_signature(candidates)
    local sequence, indices = {}, {}
    for _, segment in ipairs(candidates) do
        sequence[#sequence + 1] = amino_acid(segment)
        indices[#indices + 1] = tostring(segment)
    end
    return table.concat(sequence), table.concat(indices, ".")
end

local function filter_candidates_by_selection(candidates, exclude_selected, selected_only)
    if exclude_selected and selected_only then
        return nil, nil, "Don't band selected atoms and Band selected only cannot both be enabled"
    end
    if not exclude_selected and not selected_only then return candidates, nil, nil end
    if not selection or not selection.IsSelected then
        return nil, nil, "selection.IsSelected is unavailable"
    end

    local filtered, selected_count = {}, 0
    for _, segment in ipairs(candidates) do
        local ok, is_selected = pcall(selection.IsSelected, segment)
        if not ok then
            return nil, nil, "selection.IsSelected failed for segment " .. tostring(segment)
        end
        is_selected = is_selected and true or false
        if is_selected then selected_count = selected_count + 1 end
        if (selected_only and is_selected) or (exclude_selected and not is_selected) then
            filtered[#filtered + 1] = segment
        end
    end
    return filtered, selected_count, nil
end

local function parse_segment_indices(text)
    local result = {}
    local source = tostring(text or "")
    if source == "" then return nil, "empty source segment-index map" end
    for token in source:gmatch("[^.]+") do
        local segment = integer_value(token)
        if not segment then return nil, "invalid source segment index: " .. tostring(token) end
        result[#result + 1] = segment
    end
    if table.concat(result, ".") ~= source then
        return nil, "malformed source segment-index map"
    end
    return result
end

-- Global sequence alignment. Mismatches are allowed to keep the alignment
-- stable, but only identical residue pairs receive a source->target mapping.
local function align_sequences(source, target)
    local source_count, target_count = #source, #target
    local MATCH, MISMATCH, GAP = 3, -1, -2
    local score, trace = {}, {}

    score[0], trace[0] = {}, {}
    score[0][0] = 0
    for j = 1, target_count do
        score[0][j] = j * GAP
        trace[0][j] = "I"
    end
    for i = 1, source_count do
        score[i], trace[i] = {}, {}
        score[i][0] = i * GAP
        trace[i][0] = "D"
        local source_aa = source:sub(i, i)
        for j = 1, target_count do
            local same = source_aa == target:sub(j, j)
            local diagonal = score[i - 1][j - 1] + (same and MATCH or MISMATCH)
            local deletion = score[i - 1][j] + GAP
            local insertion = score[i][j - 1] + GAP
            local best, operation = diagonal, same and "M" or "S"
            if deletion > best then best, operation = deletion, "D" end
            if insertion > best then best, operation = insertion, "I" end
            score[i][j], trace[i][j] = best, operation
        end
    end

    local position_map = {}
    local matches, substitutions, source_only, target_only = 0, 0, 0, 0
    local i, j = source_count, target_count
    while i > 0 or j > 0 do
        local operation = trace[i][j]
        if operation == "M" then
            position_map[i] = j
            matches = matches + 1
            i, j = i - 1, j - 1
        elseif operation == "S" then
            substitutions = substitutions + 1
            i, j = i - 1, j - 1
        elseif operation == "D" then
            source_only = source_only + 1
            i = i - 1
        elseif operation == "I" then
            target_only = target_only + 1
            j = j - 1
        else
            return nil, "sequence alignment traceback failed"
        end
    end

    local denominator = math.max(source_count, target_count)
    return {
        position_map = position_map,
        matches = matches,
        substitutions = substitutions,
        source_only = source_only,
        target_only = target_only,
        identity = denominator > 0 and matches / denominator or 0.0,
        source_count = source_count,
        target_count = target_count,
    }
end

-- O/X are the farthest C-alpha pair. Y maximizes height above line O-X.
-- This gives a deterministic and well-conditioned local coordinate frame.
local function choose_frame(candidates)
    if #candidates < 3 then
        return nil, "need at least three protein residues"
    end

    local best_o, best_x, best_distance = nil, nil, -1.0
    for i = 1, #candidates - 1 do
        for j = i + 1, #candidates do
            local distance = ca_distance(candidates[i], candidates[j])
            if distance and distance > best_distance then
                best_o, best_x, best_distance = candidates[i], candidates[j], distance
            end
        end
    end
    if not best_o or best_distance <= 1.0e-6 then
        return nil, "cannot find a non-zero O-X axis"
    end

    local best_y, best_height = nil, -1.0
    for _, segment in ipairs(candidates) do
        if segment ~= best_o and segment ~= best_x then
            local doy = ca_distance(best_o, segment)
            local dxy = ca_distance(best_x, segment)
            if doy and dxy then
                local projection = (doy * doy + best_distance * best_distance - dxy * dxy)
                    / (2.0 * best_distance)
                local height2 = doy * doy - projection * projection
                if height2 < 0 and height2 > -1.0e-6 then height2 = 0 end
                if height2 >= 0 then
                    local height = math.sqrt(height2)
                    if height > best_height then
                        best_y, best_height = segment, height
                    end
                end
            end
        end
    end
    if not best_y or best_height <= 1.0e-4 then
        return nil, "candidate residues are effectively collinear"
    end

    return {
        o = best_o,
        x = best_x,
        y = best_y,
        dox = best_distance,
        height = best_height,
    }
end

local function checked_append(call)
    local before = band_count()
    if before == nil then return nil, "band.GetCount failed before add" end
    local ok, raw = pcall(call)
    local after = band_count()
    local numeric = tonumber(raw)
    local id = numeric and math.floor(numeric + 0.5) or nil
    if ok and after == before + 1 and id and id >= before + 1 and id <= after then
        return id, nil
    end
    if after and after > before then cleanup_tail(before) end
    return nil, ok and "add did not append exactly one valid band" or tostring(raw)
end

local function add_space_band(frame, rho, theta, phi)
    return checked_append(function()
        return band.Add(
            frame.o, frame.x, frame.y,
            rho, theta, phi,
            CA_ATOM, CA_ATOM, CA_ATOM
        )
    end)
end

local function create_probe_carriers(frame, radius)
    local base = band_count()
    if base == nil then return nil, "band.GetCount failed" end
    local carriers = {}
    for _, direction in ipairs(DIRECTIONS) do
        local id, err = add_space_band(frame, radius, direction.theta, direction.phi)
        if not id then
            cleanup_tail(base)
            return nil, direction.key .. " carrier failed: " .. tostring(err)
        end
        pcall(band.SetStrength, id, 0.0)
        carriers[direction.key] = id
    end
    return carriers
end

local function measure_to_carrier(segment, atom, carrier)
    local base = band_count()
    if base == nil then return nil, "band.GetCount failed before probe" end
    local id, err = checked_append(function()
        return band.AddToBandEndpoint(segment, carrier, atom)
    end)
    if not id then
        cleanup_tail(base)
        return nil, err
    end

    local length = safe_number(band.GetLength, id)
    local resolved_atom = safe_number(band.GetAtomBase, id)
    pcall(band.SetStrength, id, 0.0)
    local cleaned = cleanup_tail(base)
    if not cleaned then return nil, "could not remove a temporary probe band" end
    if length == nil then return nil, "band.GetLength failed" end
    if resolved_atom == nil or math.floor(resolved_atom + 0.5) ~= atom then
        return nil, string.format("atom %d resolved as %s", atom, tostring(resolved_atom))
    end
    return length
end

local function recover_point(frame, carriers, radius, segment, atom)
    -- The frame origin is known analytically and avoids a needless special
    -- zero-length attachment in clients that reject it.
    if segment == frame.o and atom == CA_ATOM then
        return { x = 0.0, y = 0.0, z = 0.0, segment = segment, atom = atom }
    end

    local distances = {}
    for _, direction in ipairs(DIRECTIONS) do
        local length, err = measure_to_carrier(segment, atom, carriers[direction.key])
        if length == nil then
            return nil, string.format("segment %d atom %d, %s probe: %s",
                segment, atom, direction.key, tostring(err))
        end
        distances[direction.key] = length
    end

    local denominator = 4.0 * radius
    local x = (distances.xm * distances.xm - distances.xp * distances.xp) / denominator
    local y = (distances.ym * distances.ym - distances.yp * distances.yp) / denominator
    local z = (distances.zm * distances.zm - distances.zp * distances.zp) / denominator
    return { x = x, y = y, z = z, segment = segment, atom = atom }
end

local function xyz_to_spherical(x, y, z)
    local rho = math.sqrt(x * x + y * y + z * z)
    if rho <= 1.0e-12 then return nil end
    local theta = math.acos(clamp(z / rho, -1.0, 1.0))
    local phi = atan2(y, x)
    while phi < 0.0 do phi = phi + TWO_PI end
    while phi >= TWO_PI do phi = phi - TWO_PI end
    return rho, theta, phi
end

local function squared_distance(a, b)
    local dx, dy, dz = a.x - b.x, a.y - b.y, a.z - b.z
    return dx * dx + dy * dy + dz * dz
end

local function record_point(record)
    local radial = record.rh * math.sin(record.th)
    return {
        x = radial * math.cos(record.ph),
        y = radial * math.sin(record.ph),
        z = record.rh * math.cos(record.th),
    }
end

local function noncollinear(points)
    local origin, farthest, span2 = points[1], nil, 0.0
    for _, point in ipairs(points) do
        local d2 = squared_distance(point, origin)
        if d2 > span2 then farthest, span2 = point, d2 end
    end
    if span2 <= 1.0e-12 then return false end
    local ax, ay, az = farthest.x - origin.x, farthest.y - origin.y, farthest.z - origin.z
    local cross2 = 0.0
    for _, point in ipairs(points) do
        local bx, by, bz = point.x - origin.x, point.y - origin.y, point.z - origin.z
        local cx, cy, cz = ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx
        cross2 = math.max(cross2, cx * cx + cy * cy + cz * cz)
    end
    return cross2 / span2 > math.max(1.0e-8, span2 * 1.0e-10)
end

-- Jacobi diagonalization finds the largest algebraic eigenvalue, including
-- 180-degree fits where power iteration can select the wrong quaternion.
local function rotation_quaternion(matrix)
    local vectors, scale = {}, 0.0
    for i = 1, 4 do
        vectors[i] = {}
        for j = 1, 4 do
            vectors[i][j] = i == j and 1.0 or 0.0
            scale = math.max(scale, math.abs(matrix[i][j]))
        end
    end
    if scale <= 1.0e-30 then return nil end
    for i = 1, 4 do
        for j = 1, 4 do matrix[i][j] = matrix[i][j] / scale end
    end
    for _ = 1, 80 do
        local p, q, largest = 1, 2, 0.0
        for i = 1, 3 do
            for j = i + 1, 4 do
                if math.abs(matrix[i][j]) > largest then
                    p, q, largest = i, j, math.abs(matrix[i][j])
                end
            end
        end
        if largest <= 1.0e-14 then
            local best = 1
            for i = 2, 4 do
                if matrix[i][i] > matrix[best][best] then best = i end
            end
            return { vectors[1][best], vectors[2][best], vectors[3][best], vectors[4][best] }
        end
        local tau = (matrix[q][q] - matrix[p][p]) / (2.0 * matrix[p][q])
        local t = (tau >= 0 and 1.0 or -1.0) / (math.abs(tau) + math.sqrt(1.0 + tau * tau))
        local c = 1.0 / math.sqrt(1.0 + t * t)
        local s = t * c
        local off_diagonal = matrix[p][q]
        matrix[p][p] = matrix[p][p] - t * off_diagonal
        matrix[q][q] = matrix[q][q] + t * off_diagonal
        matrix[p][q], matrix[q][p] = 0.0, 0.0
        for k = 1, 4 do
            if k ~= p and k ~= q then
                local kp, kq = matrix[k][p], matrix[k][q]
                matrix[k][p], matrix[p][k] = c * kp - s * kq, c * kp - s * kq
                matrix[k][q], matrix[q][k] = s * kp + c * kq, s * kp + c * kq
            end
            local vp, vq = vectors[k][p], vectors[k][q]
            vectors[k][p], vectors[k][q] = c * vp - s * vq, s * vp + c * vq
        end
    end
    return nil
end

local function transform_point(fit, point)
    local r, a, b = fit.rotation, fit.source_center, fit.target_center
    local x, y, z = point.x - a.x, point.y - a.y, point.z - a.z
    return {
        x = b.x + r[1][1] * x + r[1][2] * y + r[1][3] * z,
        y = b.y + r[2][1] * x + r[2][2] * y + r[2][3] * z,
        z = b.z + r[3][1] * x + r[3][2] * y + r[3][3] * z,
    }
end

-- Horn's quaternion solution to the same proper rigid least-squares fit as
-- Kabsch: equal weight for every selected CA, with no scaling or reflection.
local function fit_selected_points(source, target)
    if not noncollinear(source) then return nil, "selected source C-alpha atoms are effectively collinear" end
    if not noncollinear(target) then return nil, "selected target C-alpha atoms are effectively collinear" end
    local a, b = { x = 0, y = 0, z = 0 }, { x = 0, y = 0, z = 0 }
    for i = 1, #source do
        for _, axis in ipairs({ "x", "y", "z" }) do
            a[axis] = a[axis] + source[i][axis] / #source
            b[axis] = b[axis] + target[i][axis] / #source
        end
    end
    local cov = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } }
    for i = 1, #source do
        local p = { source[i].x - a.x, source[i].y - a.y, source[i].z - a.z }
        local q = { target[i].x - b.x, target[i].y - b.y, target[i].z - b.z }
        for j = 1, 3 do
            for k = 1, 3 do cov[j][k] = cov[j][k] + p[j] * q[k] end
        end
    end
    local xx, xy, xz = cov[1][1], cov[1][2], cov[1][3]
    local yx, yy, yz = cov[2][1], cov[2][2], cov[2][3]
    local zx, zy, zz = cov[3][1], cov[3][2], cov[3][3]
    local q = rotation_quaternion({
        { xx + yy + zz, yz - zy, zx - xz, xy - yx },
        { yz - zy, xx - yy - zz, xy + yx, zx + xz },
        { zx - xz, xy + yx, -xx + yy - zz, yz + zy },
        { xy - yx, zx + xz, yz + zy, -xx - yy + zz },
    })
    if not q then return nil, "selected C-alpha rigid fit did not converge" end
    local w, x, y, z = q[1], q[2], q[3], q[4]
    local fit = {
        source_center = a, target_center = b,
        rotation = {
            { 1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y) },
            { 2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x) },
            { 2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y) },
        },
    }
    local total2, maximum2 = 0.0, 0.0
    for i = 1, #source do
        local error2 = squared_distance(transform_point(fit, source[i]), target[i])
        total2, maximum2 = total2 + error2, math.max(maximum2, error2)
    end
    fit.rmsd, fit.maximum = math.sqrt(total2 / #source), math.sqrt(maximum2)
    return fit
end

-- In partial-coverage mode, spatial farthest-point sampling spreads anchors
-- across the whole fold instead of concentrating them in one sequence region.
local function select_ca_segments(candidates, points, frame, percent)
    local target = round_int(#candidates * percent / 100.0)
    target = math.min(#candidates, math.max(math.min(3, #candidates), target))
    if target >= #candidates then
        local all = {}
        for _, segment in ipairs(candidates) do all[#all + 1] = segment end
        return all
    end

    local selected, selected_set, candidate_set = {}, {}, {}
    for _, segment in ipairs(candidates) do candidate_set[segment] = true end
    local function add(segment)
        if candidate_set[segment] and not selected_set[segment] and points[segment] then
            selected_set[segment] = true
            selected[#selected + 1] = segment
        end
    end
    add(frame.o)
    add(frame.x)
    add(frame.y)

    while #selected < target do
        local best_segment, best_min_distance = nil, -1.0
        for _, segment in ipairs(candidates) do
            if not selected_set[segment] then
                local minimum = math.huge
                for _, chosen in ipairs(selected) do
                    minimum = math.min(minimum, squared_distance(points[segment], points[chosen]))
                end
                if minimum > best_min_distance then
                    best_segment, best_min_distance = segment, minimum
                end
            end
        end
        if not best_segment then break end
        add(best_segment)
    end

    table.sort(selected)
    return selected
end

local function is_cterminal(segment, candidate_set)
    -- At a true chain end Foldit inserts the second backbone oxygen before the
    -- sidechain, shifting sidechain heavy indices by one.
    return not candidate_set[segment + 1]
end

local function rotamer_count(segment)
    local count = safe_number(rotamer and rotamer.GetCount, segment)
    if count == nil or count < 1 then return 1 end
    return count
end

local function choose_sidechain_atoms(selected_segments, candidate_set, percent)
    local candidates = {}
    for _, segment in ipairs(selected_segments) do
        local aa = amino_acid(segment)
        local normal_max = HEAVY_MIDCHAIN[aa]
        if normal_max then
            local terminal_shift = is_cterminal(segment, candidate_set) and 1 or 0
            local first = 5 + terminal_shift
            local last = math.min(normal_max + terminal_shift, atom_count(segment))
            local side_count = math.max(0, last - first + 1)
            local chi = CHI_COUNT[aa] or 0
            local rotations = rotamer_count(segment)
            local flexibility = side_count
                * (1.0 + 0.70 * chi + 0.15 * math.log(rotations + 1.0))

            local layer = 0
            for atom = last, first, -1 do
                layer = layer + 1
                candidates[#candidates + 1] = {
                    segment = segment,
                    atom = atom,
                    score = flexibility / (layer ^ 0.85),
                }
            end
        end
    end

    table.sort(candidates, function(a, b)
        if math.abs(a.score - b.score) > 1.0e-12 then return a.score > b.score end
        if a.segment ~= b.segment then return a.segment < b.segment end
        return a.atom > b.atom
    end)

    local wanted = round_int(#candidates * percent / 100.0)
    if percent > 0 and #candidates > 0 then wanted = math.max(1, wanted) end
    wanted = math.min(#candidates, wanted)
    local result = {}
    for i = 1, wanted do result[#result + 1] = candidates[i] end
    return result, #candidates
end

local function make_record(frame, point, kind, strength)
    -- The same translation is applied to every atom. Thus all internal
    -- distances and the complete conformation are preserved exactly, while
    -- the origin receives a legal positive rho.
    local x, y, z = point.x, point.y, point.z + RHO_SHIFT
    local rho, theta, phi = xyz_to_spherical(x, y, z)
    if not rho then return nil, "translated point still has rho=0" end
    return {
        t = "space", k = kind,
        rb = point.segment, re = 0,
        ab = point.atom, ae = 0,
        s = strength, gl = GOAL_LENGTH, en = true,
        og = frame.o, xs = frame.x, ys = frame.y,
        rh = rho, th = theta, ph = phi,
        ao = CA_ATOM, ax = CA_ATOM, ay = CA_ATOM,
    }
end

local function serialize_record(record)
    return string.format(
        "{t=%s,k=%s,rb=%d,re=%d,ab=%d,ae=%d,s=%.6f,gl=%.6f,en=%s," ..
        "og=%d,xs=%d,ys=%d,rh=%.12f,th=%.12f,ph=%.12f,ao=%d,ax=%d,ay=%d}",
        record.t, record.k,
        record.rb, record.re, record.ab, record.ae,
        record.s, record.gl, tostring(record.en),
        record.og, record.xs, record.ys,
        record.rh, record.th, record.ph,
        record.ao, record.ax, record.ay
    )
end

local function serialize_payload(records, metadata)
    local encoded = {}
    for _, record in ipairs(records) do encoded[#encoded + 1] = serialize_record(record) end
    local meta = string.format(
        "|bis={{v=1,n=%d,pn=%d,seq=%s,idx=%s,count=%d,ca=%d,bb=%d,sc=%d," ..
        "bbp=%d,scp=%d,full=%s,exsel=%s,selonly=%s," ..
        "o=%d,x=%d,y=%d,a=%d,tx=0.000000000000," ..
        "ty=0.000000000000,tz=%.12f}}",
        metadata.n, metadata.pn, metadata.sequence, metadata.indices,
        #records, metadata.ca_count, metadata.backbone_count, metadata.sidechain_count,
        metadata.ca_percent, metadata.sidechain_percent, tostring(metadata.full_backbone),
        tostring(metadata.exclude_selected), tostring(metadata.selected_only),
        metadata.frame.o, metadata.frame.x, metadata.frame.y, CA_ATOM, RHO_SHIFT
    )
    return "{" .. table.concat(encoded, ",") .. "}" .. meta
end

local function export_payload(ca_percent, sidechain_percent, full_backbone,
    exclude_selected, selected_only)
    if exclude_selected and selected_only then
        return nil, "Don't band selected atoms conflicts with Band selected only"
    end
    local initial = band_count()
    if initial == nil then return nil, "band.GetCount failed before export" end
    set_undo(false)

    local ok, payload_or_error, export_info = pcall(function()
        local segment_count = math.floor(safe_number(structure.GetCount) or 0)
        local candidates = protein_candidates(segment_count)
        local band_candidates, selected_count, filter_error = filter_candidates_by_selection(
            candidates, exclude_selected, selected_only
        )
        if not band_candidates then error(filter_error) end
        if #band_candidates == 0 then
            error("selection filter leaves no protein residues to band")
        end
        if exclude_selected or selected_only then
            printf("[EXPORT] selection filter: mode=%s selected=%d eligible=%d/%d",
                selected_only and "selected-only" or "exclude-selected",
                selected_count, #band_candidates, #candidates)
        end
        local frame, frame_error = choose_frame(candidates)
        if not frame then error(frame_error) end

        local radius = clamp(frame.dox * 1.61803398875 + 0.371, 5.0, 900.0)
        if math.abs(radius - frame.dox) <= 1.0e-4 then radius = radius + 0.731 end
        local carriers, carrier_error = create_probe_carriers(frame, radius)
        if not carriers then error(carrier_error) end

        printf("[EXPORT] frame O=%d X=%d Y=%d, OX=%.6f A, height=%.6f A, probe R=%.6f A",
            frame.o, frame.x, frame.y, frame.dox, frame.height, radius)
        printf("[EXPORT] recovering %d C-alpha coordinates...", #candidates)

        local ca_points = {}
        for index, segment in ipairs(candidates) do
            local point, point_error = recover_point(frame, carriers, radius, segment, CA_ATOM)
            if not point then error(point_error) end
            ca_points[segment] = point
            if index % 50 == 0 then
                printf("[EXPORT] C-alpha %d/%d", index, #candidates)
            end
        end

        local selected = select_ca_segments(band_candidates, ca_points, frame, ca_percent)
        local candidate_set = {}
        for _, segment in ipairs(candidates) do candidate_set[segment] = true end

        local side_atoms, side_total = choose_sidechain_atoms(
            selected, candidate_set, sidechain_percent
        )
        local records = {}
        local backbone_count = 0

        local function append_point(point, kind, strength)
            local record, record_error = make_record(frame, point, kind, strength)
            if not record then error(record_error) end
            records[#records + 1] = record
        end

        -- C-alpha is always the primary backbone anchor.
        for _, segment in ipairs(selected) do
            append_point(ca_points[segment], "ca", BACKBONE_STRENGTH)
            backbone_count = backbone_count + 1
        end

        -- Optional N/C/O anchors make the backbone atom-level target explicit.
        if full_backbone then
            local extra_atoms = { 1, 3, 4 }
            local done, total = 0, #selected * #extra_atoms
            for _, segment in ipairs(selected) do
                for _, atom in ipairs(extra_atoms) do
                    local point, point_error = recover_point(frame, carriers, radius, segment, atom)
                    if not point then error(point_error) end
                    append_point(point, "bb", BACKBONE_STRENGTH)
                    backbone_count = backbone_count + 1
                    done = done + 1
                    if done % 50 == 0 then printf("[EXPORT] extra backbone %d/%d", done, total) end
                end
            end
        end

        local sidechain_count, sidechain_skipped = 0, 0
        for index, item in ipairs(side_atoms) do
            local point, point_error = recover_point(
                frame, carriers, radius, item.segment, item.atom
            )
            if point then
                append_point(point, "sc", SIDECHAIN_STRENGTH)
                sidechain_count = sidechain_count + 1
            else
                sidechain_skipped = sidechain_skipped + 1
                printf("[EXPORT] skipped sidechain segment %d atom %d: %s",
                    item.segment, item.atom, tostring(point_error))
            end
            if index % 50 == 0 then printf("[EXPORT] sidechain %d/%d", index, #side_atoms) end
        end

        local sequence, indices = candidate_signature(candidates)
        local payload = serialize_payload(records, {
            n = segment_count,
            pn = #candidates,
            sequence = sequence,
            indices = indices,
            ca_count = #selected,
            backbone_count = backbone_count,
            sidechain_count = sidechain_count,
            ca_percent = ca_percent,
            sidechain_percent = sidechain_percent,
            full_backbone = full_backbone,
            exclude_selected = exclude_selected,
            selected_only = selected_only,
            frame = frame,
        })
        return payload, {
            records = #records,
            ca = #selected,
            backbone = backbone_count,
            sidechain = sidechain_count,
            sidechain_requested = #side_atoms,
            sidechain_available = side_total,
            sidechain_skipped = sidechain_skipped,
            eligible = #band_candidates,
            frame = frame,
        }
    end)

    local cleaned = cleanup_tail(initial)
    set_undo(true)
    if not cleaned then
        return nil, "temporary-band cleanup failed; inspect bands before continuing"
    end
    if not ok then return nil, tostring(payload_or_error) end
    return payload_or_error, nil, export_info
end

local function trim(value)
    return (tostring(value or ""):gsub("^%s+", ""):gsub("%s+$", ""))
end

local function parse_key_values(body)
    local values = {}
    for part in tostring(body):gmatch("[^,]+") do
        local key, value = part:match("^([%a_][%w_]*)=(.+)$")
        if not key then return nil, "invalid field: " .. tostring(part) end
        if values[key] ~= nil then return nil, "duplicate field: " .. key end
        values[key] = trim(value)
    end
    return values
end

local function parse_boolean(value)
    if value == "true" or value == "1" then return true end
    if value == "false" or value == "0" then return false end
    return nil
end

local function parse_record(body, index)
    local values, err = parse_key_values(body)
    if not values then return nil, err end
    local record = {
        t = values.t,
        k = values.k or "?",
        rb = integer_value(values.rb), re = integer_value(values.re),
        ab = integer_value(values.ab), ae = integer_value(values.ae),
        s = finite_number(values.s), gl = finite_number(values.gl),
        en = parse_boolean(values.en),
        og = integer_value(values.og), xs = integer_value(values.xs),
        ys = integer_value(values.ys),
        rh = finite_number(values.rh), th = finite_number(values.th),
        ph = finite_number(values.ph),
        ao = integer_value(values.ao), ax = integer_value(values.ax),
        ay = integer_value(values.ay),
    }
    local required = {
        "rb", "re", "ab", "ae", "s", "gl", "en",
        "og", "xs", "ys", "rh", "th", "ph", "ao", "ax", "ay",
    }
    for _, key in ipairs(required) do
        if record[key] == nil then
            return nil, string.format("record %d has invalid/missing %s", index, key)
        end
    end
    record.ph = normalize_phi(record.ph)
    if record.t ~= "space" then
        return nil, string.format("record %d is not t=space", index)
    end
    return record
end

local function parse_payload(input)
    local compact = tostring(input or ""):gsub("%s+", "")
    if compact == "" then return nil, nil, "Bands data is empty" end
    local separator = compact:find("|bis=", 1, true)
    if not separator then return nil, nil, "missing |bis= metadata" end
    local band_text = compact:sub(1, separator - 1)
    local meta_text = compact:sub(separator + 5)
    if band_text:sub(1, 2) ~= "{{" or band_text:sub(-2) ~= "}}" then
        return nil, nil, "band table must be wrapped in {{...}}"
    end
    if meta_text:sub(1, 2) ~= "{{" or meta_text:sub(-2) ~= "}}" then
        return nil, nil, "bis metadata must be wrapped in {{...}}"
    end

    local records = {}
    for body in band_text:gmatch("{([^{}]+)}") do
        local record, record_error = parse_record(body, #records + 1)
        if not record then return nil, nil, record_error end
        records[#records + 1] = record
    end
    if #records == 0 then return nil, nil, "payload contains no bands" end

    local metadata, meta_error = parse_key_values(meta_text:sub(3, -3))
    if not metadata then return nil, nil, meta_error end
    return records, metadata, nil
end

local function validate_payload(records, metadata)
    local version = integer_value(metadata.v)
    local expected_n = integer_value(metadata.n)
    local expected_pn = integer_value(metadata.pn)
    local expected_count = integer_value(metadata.count)
    local source_frame = {
        o = integer_value(metadata.o),
        x = integer_value(metadata.x),
        y = integer_value(metadata.y),
    }
    if version ~= 1 and version ~= 2 then
        return nil, "unsupported bis version: " .. tostring(metadata.v)
    end
    if not expected_n or not expected_pn or not expected_count then
        return nil, "invalid n/pn/count metadata"
    end
    if expected_count ~= #records then
        return nil, string.format("metadata says %d records, parsed %d", expected_count, #records)
    end
    if not source_frame.o or not source_frame.x or not source_frame.y then
        return nil, "invalid frame metadata"
    end
    if source_frame.o == source_frame.x or source_frame.o == source_frame.y
        or source_frame.x == source_frame.y then
        return nil, "source frame residues are not distinct"
    end

    local source_sequence = tostring(metadata.seq or "")
    local source_indices, indices_error = parse_segment_indices(metadata.idx)
    if not source_indices then return nil, indices_error end
    if #source_sequence ~= expected_pn or #source_indices ~= expected_pn then
        return nil, string.format(
            "source signature mismatch: pn=%d sequence=%d indices=%d",
            expected_pn, #source_sequence, #source_indices
        )
    end

    local source_position, source_candidate_set = {}, {}
    local previous = 0
    for position, segment in ipairs(source_indices) do
        if segment < 1 or segment > expected_n or segment <= previous then
            return nil, string.format("invalid source segment index %d at protein position %d",
                segment, position)
        end
        previous = segment
        source_position[segment] = position
        source_candidate_set[segment] = true
    end
    if not source_position[source_frame.o] or not source_position[source_frame.x]
        or not source_position[source_frame.y] then
        return nil, "source frame is not contained in the source protein-index map"
    end

    local target_segment_count = math.floor(safe_number(structure.GetCount) or 0)
    local target_candidates = protein_candidates(target_segment_count)
    local target_sequence = candidate_signature(target_candidates)
    local alignment, alignment_error = align_sequences(source_sequence, target_sequence)
    if not alignment then return nil, alignment_error end
    if alignment.matches < 3 or alignment.identity < MIN_ALIGNMENT_IDENTITY then
        return nil, string.format(
            "sequences are too different to map safely: matches=%d source=%d target=%d identity=%.1f%%",
            alignment.matches, #source_sequence, #target_sequence, alignment.identity * 100.0
        )
    end

    local segment_map, target_candidate_set = {}, {}
    for _, segment in ipairs(target_candidates) do target_candidate_set[segment] = true end
    for source_ordinal, target_ordinal in pairs(alignment.position_map) do
        segment_map[source_indices[source_ordinal]] = target_candidates[target_ordinal]
    end

    local mapped_records = {}
    local skipped_unmapped, skipped_sidechain = 0, 0
    for index, record in ipairs(records) do
        if record.re ~= 0 or record.ae ~= 0 then
            return nil, string.format("record %d is not a BiS attachment", index)
        end
        if not source_position[record.rb] then
            return nil, string.format("record %d refers to a non-protein source segment", index)
        end
        if record.ab < 1 then
            return nil, string.format("record %d has an invalid source atom index", index)
        end
        if record.og ~= source_frame.o or record.xs ~= source_frame.x
            or record.ys ~= source_frame.y
            or record.ao ~= CA_ATOM or record.ax ~= CA_ATOM or record.ay ~= CA_ATOM then
            return nil, string.format("record %d uses a different frame", index)
        end
        if record.rh <= 0.0 or record.th < -1.0e-9 or record.th > PI + 1.0e-9 then
            return nil, string.format("record %d has invalid spherical coordinates", index)
        end
        if record.s < 0.0 or record.s > 10.0 or record.gl < 0.0 then
            return nil, string.format("record %d has invalid strength/goal", index)
        end

        local target_segment = segment_map[record.rb]
        if not target_segment then
            skipped_unmapped = skipped_unmapped + 1
        else
            local mapped = {}
            for key, value in pairs(record) do mapped[key] = value end
            mapped.source_record = index
            mapped.source_segment = record.rb
            mapped.rb = target_segment

            if mapped.k == "sc" then
                local source_shift = is_cterminal(record.rb, source_candidate_set) and 1 or 0
                local target_shift = is_cterminal(target_segment, target_candidate_set) and 1 or 0
                mapped.ab = mapped.ab + target_shift - source_shift
            end

            if mapped.ab < 1 or mapped.ab > atom_count(mapped.rb) then
                if mapped.k == "sc" then
                    skipped_sidechain = skipped_sidechain + 1
                else
                    return nil, string.format(
                        "record %d maps to unavailable target atom %d on segment %d",
                        index, mapped.ab, mapped.rb
                    )
                end
            else
                mapped_records[#mapped_records + 1] = mapped
            end
        end
    end
    if #mapped_records == 0 then return nil, "alignment left no restorable bands" end

    return {
        records = mapped_records,
        alignment = alignment,
        skipped_unmapped = skipped_unmapped,
        skipped_sidechain = skipped_sidechain,
        source_segment_count = expected_n,
        target_segment_count = target_segment_count,
        target_candidates = target_candidates,
    }
end

local function median(values)
    table.sort(values)
    local middle = math.floor(#values / 2) + 1
    if #values % 2 == 1 then return values[middle] end
    return (values[middle - 1] + values[middle]) / 2.0
end

local function deviation_summary(values)
    local sum, sum2, maximum = 0.0, 0.0, 0.0
    for _, value in ipairs(values) do
        sum, sum2, maximum = sum + value, sum2 + value * value, math.max(maximum, value)
    end
    return {
        count = #values, median = median(values), mean = sum / #values,
        rms = math.sqrt(sum2 / #values), maximum = maximum,
    }
end

local function all_indices(count)
    local indices = {}
    for i = 1, count do indices[i] = i end
    return indices
end

local function segment_list(segments, indices)
    local result = {}
    for _, i in ipairs(indices) do result[#result + 1] = tostring(segments[i]) end
    return table.concat(result, ",")
end

-- Compare source and target CA distances before any coordinate recovery.
-- For selected mode, recovered coordinates supply the same statistic without
-- another round of Foldit API calls. Cache every unordered pair only once.
local function pair_errors(source, segments, target)
    local errors = {}
    for i = 1, #source do errors[i] = {} end
    for i = 1, #source - 1 do
        for j = i + 1, #source do
            local reference = math.sqrt(squared_distance(source[i], source[j]))
            local observed
            if target then observed = math.sqrt(squared_distance(target[i], target[j]))
            else observed = finite_number(ca_distance(segments[i], segments[j])) end
            if not observed or observed < 0 then
                return nil, string.format("cannot measure C-alpha distance %d-%d", segments[i], segments[j])
            end
            errors[i][j], errors[j][i] = math.abs(observed - reference), math.abs(observed - reference)
        end
    end
    return errors
end

local function report_pair_errors(label, errors, indices, segments)
    local values, worst = {}, {}
    for a = 1, #indices - 1 do
        for b = a + 1, #indices do
            local i, j = indices[a], indices[b]
            local value = errors[i][j]
            values[#values + 1] = value
            if #worst < 3 or value > worst[#worst].value then
                worst[#worst + 1] = { i = i, j = j, value = value }
                table.sort(worst, function(x, y) return x.value > y.value end)
                if #worst > 3 then table.remove(worst) end
            end
        end
    end
    local stats = deviation_summary(values)
    printf("[RESTORE] %s pair-distance errors: pairs=%d median=%.6f A mean=%.6f A RMS=%.6f A max=%.6f A",
        label, stats.count, stats.median, stats.mean, stats.rms, stats.maximum)
    for rank, pair in ipairs(worst) do
        printf("[RESTORE] %s worst pair %d: segments=%d-%d abs-distance-error=%.6f A",
            label, rank, segments[pair.i], segments[pair.j], pair.value)
    end
end

local function sample_automatic_ca(eligible, ca_records)
    local count = math.min(AUTO_CA_SAMPLE, #eligible)
    local segments, source = {}, {}
    -- One pseudorandom residue per sequence stratum gives repeatable coverage,
    -- without changing Foldit's global math.random state or preferring termini.
    local seed = (#eligible * 104729 + eligible[1]) % 2147483647
    for i = 1, count do
        local low = math.floor((i - 1) * #eligible / count) + 1
        local high = math.floor(i * #eligible / count)
        seed = (seed * 16807) % 2147483647
        local segment = eligible[low + seed % (high - low + 1)]
        segments[i], source[i] = segment, record_point(ca_records[segment])
    end
    return segments, source
end

local function prune_automatic_anchors(errors, segments)
    local indices, removed = all_indices(#segments), {}
    local limit = math.floor(#segments * AUTO_MAX_REMOVE_FRACTION)
    if #segments < AUTO_MIN_PRUNE_SAMPLE then limit = 0 end
    printf("[RESTORE] automatic pruning: pair-median floor=%.3f A removal-limit=%d/%d",
        AUTO_PAIR_TOLERANCE, limit, #segments)
    if #segments < AUTO_MIN_PRUNE_SAMPLE then
        print("[RESTORE] automatic pruning disabled: fewer than " .. AUTO_MIN_PRUNE_SAMPLE .. " candidates")
        return indices, removed
    end
    while true do
        local scores, population = {}, {}
        local worst_position, worst_score = 1, -1.0
        for position, i in ipairs(indices) do
            local distances = {}
            for _, j in ipairs(indices) do
                if i ~= j then distances[#distances + 1] = errors[i][j] end
            end
            scores[position] = median(distances)
            population[#population + 1] = scores[position]
            if scores[position] > worst_score then
                worst_position, worst_score = position, scores[position]
            end
        end
        local center = median(population)
        local deviations = {}
        for _, score in ipairs(scores) do deviations[#deviations + 1] = math.abs(score - center) end
        local cutoff = math.max(AUTO_PAIR_TOLERANCE, center + 3.0 * 1.4826 * median(deviations))
        if worst_score <= cutoff then
            printf("[RESTORE] automatic core: median-segment-error=%.6f A worst=%.6f A cutoff=%.6f A",
                center, worst_score, cutoff)
            return indices, removed
        end
        if #removed >= limit or #indices <= 3 then
            report_pair_errors("automatic unresolved core", errors, indices, segments)
            return nil, string.format(
                "automatic anchor pruning reached its removal limit with outliers remaining " ..
                "(worst median=%.3f A cutoff=%.3f A); select trusted regions and enable the checkbox",
                worst_score, cutoff)
        end
        local i = table.remove(indices, worst_position)
        removed[#removed + 1] = i
        printf("[RESTORE] automatic excluded segment=%d median-distance-error=%.6f A cutoff=%.6f A",
            segments[i], worst_score, cutoff)
    end
end

local function report_fit_errors(fit, source, target, segments, indices, automatic)
    local errors, ranked, kept = {}, {}, {}
    for _, i in ipairs(indices) do kept[i] = true end
    for i = 1, #source do
        local value = math.sqrt(squared_distance(transform_point(fit, source[i]), target[i]))
        errors[#errors + 1] = value
        ranked[#ranked + 1] = { i = i, value = value }
    end
    local stats = deviation_summary(errors)
    printf("[RESTORE] %s candidate CA deviations after fit: n=%d median=%.6f A mean=%.6f A RMSD=%.6f A max=%.6f A",
        automatic and "automatic" or "selected", #source, stats.median, stats.mean, stats.rms, stats.maximum)
    table.sort(ranked, function(a, b) return a.value > b.value end)
    for rank = 1, math.min(5, #ranked) do
        local item = ranked[rank]
        printf("[RESTORE] largest CA deviation %d: segment=%d deviation=%.6f A anchor=%s",
            rank, segments[item.i], item.value, kept[item.i] and "used" or "excluded")
    end
end

local function align_plan(plan, align_selected)
    if align_selected and (not selection or not selection.IsSelected) then
        return nil, "Align to selected C-alpha requires selection.IsSelected"
    end
    local ca_records = {}
    for _, record in ipairs(plan.records) do
        if record.ab == CA_ATOM then ca_records[record.rb] = record end
    end
    local segments, source, selected_count, eligible = {}, {}, 0, {}
    for _, segment in ipairs(plan.target_candidates) do
        if ca_records[segment] then eligible[#eligible + 1] = segment end
        if align_selected then
            local ok, selected = pcall(selection.IsSelected, segment)
            if not ok then return nil, "selection.IsSelected failed for segment " .. tostring(segment) end
            if selected then
                selected_count = selected_count + 1
                if ca_records[segment] then
                    segments[#segments + 1] = segment
                    source[#source + 1] = record_point(ca_records[segment])
                end
            end
        end
    end
    if not align_selected then
        if #eligible < 3 then
            return nil, "Automatic C-alpha alignment needs at least 3 residues with saved CA data"
        end
        segments, source = sample_automatic_ca(eligible, ca_records)
    end
    if #segments < 3 then
        return nil, string.format(
            "Align to selected C-alpha needs at least 3 selected residues with saved CA data " ..
            "(selected=%d, usable=%d). Select more residues or export higher C-alpha coverage.",
            selected_count, #segments)
    end
    local indices, removed, distances = all_indices(#segments), {}, nil
    if not align_selected then
        printf("[RESTORE] automatic C-alpha candidates: available=%d sampled=%d segments=%s",
            #eligible, #segments, segment_list(segments, indices))
        local distance_error
        distances, distance_error = pair_errors(source, segments)
        if not distances then return nil, distance_error end
        report_pair_errors("automatic candidates", distances, indices, segments)
        indices, removed = prune_automatic_anchors(distances, segments)
        if not indices then return nil, removed end
        report_pair_errors("automatic retained", distances, indices, segments)
    end
    local kept_segments, kept_source = {}, {}
    for _, i in ipairs(indices) do
        kept_segments[#kept_segments + 1], kept_source[#kept_source + 1] = segments[i], source[i]
    end
    if not noncollinear(kept_source) then
        return nil, "alignment source C-alpha atoms are effectively collinear; select spread-out regions"
    end
    -- This frame is only a measurement/serialization basis. The entire selected
    -- group determines the fit, independently of the original three anchors.
    local frame, frame_error = choose_frame(kept_segments)
    if not frame then return nil, "alignment target C-alpha frame: " .. tostring(frame_error) end
    local base = band_count()
    if base == nil then return nil, "band.GetCount failed before alignment" end
    set_undo(false)
    local ok, result = pcall(function()
        local radius = clamp(frame.dox * 1.61803398875 + 0.371, 5.0, 900.0)
        if math.abs(radius - frame.dox) <= 1.0e-4 then radius = radius + 0.731 end
        local carriers, carrier_error = create_probe_carriers(frame, radius)
        if not carriers then error(carrier_error) end
        local target = {}
        for i, segment in ipairs(segments) do
            local point, point_error = recover_point(frame, carriers, radius, segment, CA_ATOM)
            if not point then error(point_error) end
            target[i] = point
        end
        local kept_target = {}
        for _, i in ipairs(indices) do kept_target[#kept_target + 1] = target[i] end
        local fit, fit_error = fit_selected_points(kept_source, kept_target)
        if not fit then error(fit_error) end
        if align_selected then
            local distance_error
            distances, distance_error = pair_errors(source, segments, target)
            if not distances then error(distance_error) end
            report_pair_errors("selected", distances, indices, segments)
        end
        printf("[RESTORE] %s anchor segments: %s", align_selected and "selected" or "automatic retained",
            segment_list(segments, indices))
        report_fit_errors(fit, source, target, segments, indices, not align_selected)
        for _, record in ipairs(plan.records) do
            local point = transform_point(fit, record_point(record))
            -- As in Export, use one common 0.001 A translation to avoid rho=0.
            -- The source's common shift is already absorbed by the fitted offset.
            local rho, theta, phi = xyz_to_spherical(point.x, point.y, point.z + RHO_SHIFT)
            if not rho then error("aligned endpoint has rho=0 after translation") end
            record.rh, record.th, record.ph = rho, theta, phi
            record.og, record.xs, record.ys = frame.o, frame.x, frame.y
        end
        plan.frame = frame
        return {
            count = #indices, sampled = #segments, removed = #removed,
            skipped = align_selected and selected_count - #segments or #plan.target_candidates - #eligible,
            rmsd = fit.rmsd, maximum = fit.maximum,
        }
    end)
    local cleaned = cleanup_tail(base)
    set_undo(true)
    if not cleaned then return nil, "could not remove temporary alignment probe bands" end
    if not ok then return nil, tostring(result) end
    return result
end

local function attach_aligned_target(record, measuring)
    local carrier, carrier_error = checked_append(function()
        return band.Add(
            record.og, record.xs, record.ys,
            record.rh, record.th, record.ph,
            record.ao, record.ax, record.ay
        )
    end)
    if not carrier then
        return nil, nil, "carrier: " .. tostring(carrier_error)
    end
    local neutral_ok, neutral_error = pcall(band.SetStrength, carrier, 0.0)
    if not neutral_ok then
        return nil, nil, "neutralize carrier: " .. tostring(neutral_error)
    end

    local child, child_error = checked_append(function()
        return band.AddToBandEndpoint(record.rb, carrier, record.ab)
    end)
    if not child then
        return nil, nil, "attachment: " .. tostring(child_error)
    end
    if measuring then
        local ok, err = pcall(band.SetStrength, child, 0.0)
        if not ok then return nil, nil, "neutralize probe: " .. tostring(err) end
    end

    local resolved_atom = safe_number(band.GetAtomBase, child)
    if resolved_atom == nil or math.floor(resolved_atom + 0.5) ~= record.ab then
        return nil, nil, string.format("atom %d resolved as %s", record.ab, tostring(resolved_atom))
    end
    return carrier, child
end

local function rank_sidechains(groups, percent, max_bands)
    if percent == 0 or #groups == 0 then return {}, 0, 0 end
    local initial = band_count()
    if initial == nil then return nil, "band.GetCount failed before sidechain measurements" end
    -- DeleteAll(true) also removes recipe bands that existed before this run.
    local bulk_cleanup = band.DeleteAll and safe_number(band.GetCount, true) == 0
    local ranked, failed = {}, 0
    set_undo(false)
    local ok, err = pcall(function()
        for index, group in ipairs(groups) do
            local squared = 0.0
            local measured = 0
            for _, record in ipairs(group.records) do
                local _, child, probe_error = attach_aligned_target(record, true)
                local length = child and finite_number(safe_number(band.GetLength, child))
                if length == nil or length < 0 then
                    failed = failed + 1
                    if failed <= 5 then
                        printf("[RESTORE] sidechain seg %d atom %d skipped: %s",
                            record.rb, record.ab, probe_error or "invalid band length")
                    end
                    break
                end
                record.deviation = length
                measured = measured + 1
                squared = squared + length * length
            end
            if measured == #group.records then
                group.mean_squared = squared / measured
                ranked[#ranked + 1] = group
            end
            if index % 50 == 0 then
                printf("[RESTORE] measured sidechains %d/%d", index, #groups)
            end
        end
    end)
    if bulk_cleanup and (band_count() or initial) > initial then pcall(band.DeleteAll, true) end
    local cleaned = cleanup_tail(initial)
    set_undo(true)
    if not cleaned then return nil, "could not remove temporary sidechain measurement bands" end
    if not ok then return nil, tostring(err) end

    table.sort(ranked, function(a, b)
        if a.mean_squared ~= b.mean_squared then return a.mean_squared > b.mean_squared end
        return a.segment < b.segment
    end)
    local wanted = math.min(#ranked, math.max(1, round_int(#ranked * percent / 100.0)))
    local chosen = {}
    for i = 1, wanted do
        local records = ranked[i].records
        if #records > max_bands then
            table.sort(records, function(a, b)
                if a.deviation ~= b.deviation then return a.deviation > b.deviation end
                return a.source_record < b.source_record
            end)
        end
        for j = 1, math.min(#records, max_bands) do chosen[records[j]] = true end
    end
    return chosen, #ranked, wanted
end

local function filter_restore_records(plan, sidechain_percent, max_bands, exclude_selected)
    local eligible, _, selection_error = filter_candidates_by_selection(
        plan.target_candidates, exclude_selected, false
    )
    if not eligible then return nil, selection_error end
    local allowed = {}
    for _, segment in ipairs(eligible) do allowed[segment] = true end

    local groups, by_segment, skipped_selected = {}, {}, 0
    for _, record in ipairs(plan.records) do
        local segment = record.rb
        if not allowed[segment] then
            skipped_selected = skipped_selected + 1
        elseif record.k == "sc" then
            local group = by_segment[segment]
            if not group then
                group = { segment = segment, records = {} }
                groups[#groups + 1], by_segment[segment] = group, group
            end
            group.records[#group.records + 1] = record
        end
    end
    local chosen, measured, wanted = rank_sidechains(groups, sidechain_percent, max_bands)
    if not chosen then return nil, measured end
    printf("[RESTORE] sidechains: requested=%d%% candidates=%d measured=%d kept=%d max-bands=%d",
        sidechain_percent, #groups, measured, wanted, max_bands)
    if exclude_selected then
        printf("[RESTORE] skipped %d records on selected segments", skipped_selected)
    end
    local filtered = {}
    for _, record in ipairs(plan.records) do
        if allowed[record.rb] and (record.k ~= "sc" or chosen[record]) then
            filtered[#filtered + 1] = record
        end
    end
    return filtered
end

local function restore_one(record)
    local base = band_count()
    if base == nil then return false, "band.GetCount failed" end
    local carrier, child, err = attach_aligned_target(record, false)
    if not carrier then
        cleanup_tail(base)
        return false, err
    end

    local configured, configure_error = pcall(function()
        band.SetGoalLength(child, record.gl)
        band.SetStrength(child, record.s)
        if not record.en then
            if not band.Disable then error("band.Disable is unavailable") end
            band.Disable(child)
        end
    end)
    if not configured then
        cleanup_tail(base)
        return false, "configure attachment: " .. tostring(configure_error)
    end

    local deleted, delete_error = pcall(band.Delete, carrier)
    if not deleted or band_count() ~= base + 1 then
        cleanup_tail(base)
        return false, "delete carrier: " .. tostring(delete_error)
    end
    return true
end

local function restore_payload(input, align_selected, sidechain_percent, max_bands, exclude_selected)
    local records, metadata, parse_error = parse_payload(input)
    if not records then return false, parse_error end
    local plan, validation_error = validate_payload(records, metadata)
    if not plan then return false, validation_error end

    local fit, fit_error = align_plan(plan, align_selected)
    if not fit then return false, fit_error end
    if align_selected then
        printf("[RESTORE] selected C-alpha fit: used=%d skipped-without-CA-data=%d RMSD=%.6f A max=%.6f A",
            fit.count, fit.skipped, fit.rmsd, fit.maximum)
    else
        printf("[RESTORE] automatic C-alpha fit: sampled=%d used=%d excluded=%d skipped-without-CA-data=%d RMSD=%.6f A max=%.6f A",
            fit.sampled, fit.count, fit.removed, fit.skipped, fit.rmsd, fit.maximum)
    end

    local alignment = plan.alignment
    printf("[RESTORE] sequence map: source=%d target=%d exact=%d (%.1f%%), substitutions=%d, source-only=%d, target-only=%d",
        alignment.source_count, alignment.target_count, alignment.matches,
        alignment.identity * 100.0, alignment.substitutions,
        alignment.source_only, alignment.target_only)
    if plan.source_segment_count ~= plan.target_segment_count then
        printf("[RESTORE] total segments differ: source=%d target=%d (handled by residue mapping)",
            plan.source_segment_count, plan.target_segment_count)
    end
    if plan.skipped_unmapped > 0 or plan.skipped_sidechain > 0 then
        printf("[RESTORE] skipped before creation: unmapped-residue=%d unavailable-sidechain=%d",
            plan.skipped_unmapped, plan.skipped_sidechain)
    end
    printf("[RESTORE] validated %d/%d records; target frame O=%d X=%d Y=%d",
        #plan.records, #records, plan.frame.o, plan.frame.x, plan.frame.y)
    local eligible, filter_error = filter_restore_records(plan, sidechain_percent, max_bands, exclude_selected)
    if not eligible then return false, filter_error end
    local skipped = #records - #eligible
    local initial = band_count()
    if initial == nil then return false, "band.GetCount failed before restore" end

    local created, failed = 0, 0
    local first_errors = {}
    set_undo(false)
    local loop_ok, loop_error = pcall(function()
        for index, record in ipairs(eligible) do
            local ok, err = restore_one(record)
            if ok then
                created = created + 1
            else
                failed = failed + 1
                if #first_errors < 10 then
                    first_errors[#first_errors + 1] = string.format(
                        "record %d (%s, source seg %d -> target seg %d atom %d): %s",
                        record.source_record or index, record.k,
                        record.source_segment or record.rb, record.rb, record.ab, tostring(err)
                    )
                end
            end
            if index % 100 == 0 then printf("[RESTORE] %d/%d", index, #plan.records) end
        end
    end)
    set_undo(true)

    for _, message in ipairs(first_errors) do print("[RESTORE] " .. message) end
    if failed > #first_errors then
        printf("[RESTORE] ... and %d more failures", failed - #first_errors)
    end

    if not loop_ok or failed > 0 then
        local rolled_back = cleanup_tail(initial)
        printf("[RESTORE] import rolled back: attempted=%d created=%d failed=%d cleanup=%s",
            created + failed, created, failed, rolled_back and "OK" or "FAILED")
        if not loop_ok then
            return false, string.format("restore stopped after %d created: %s", created, tostring(loop_error))
        end
        if not rolled_back then
            return false, string.format("%d of %d bands failed and rollback was incomplete",
                failed, #eligible)
        end
        return false, string.format("%d of %d bands failed; no imported bands were kept",
            failed, #eligible)
    end

    printf("[RESTORE] done: created=%d skipped=%d failed=0 bands=%d->%s",
        created, skipped,
        initial, tostring(band_count()))
    return true
end

local function run_dialog()
    if not dialog or not dialog.CreateDialog or not dialog.Show then
        print("Foldit dialog API is unavailable.")
        return
    end

    local ca_percent = DEFAULT_CA_PERCENT
    local sidechain_percent = DEFAULT_SIDECHAIN_PERCENT
    local restore_sidechain_percent = DEFAULT_RESTORE_SIDECHAIN_PERCENT
    local restore_bands_per_sidechain = DEFAULT_BANDS_PER_SIDECHAIN
    local full_backbone = DEFAULT_FULL_BACKBONE
    local exclude_selected = DEFAULT_EXCLUDE_SELECTED
    local selected_only = DEFAULT_SELECTED_ONLY
    local align_selected = DEFAULT_ALIGN_SELECTED
    local serialized_text = ""

    while true do
        local ask = dialog.CreateDialog("BiS Conformation Transfer v" .. VERSION)
        dialog.AddLabel("Source: Export/copy. Target: paste/Restore; small indels auto-align.")
        ask.ca = dialog.AddSlider("Export C-alpha %", ca_percent, 1, 100, 0)
        ask.side = dialog.AddSlider("Export sidechain %", sidechain_percent, 0, 100, 0)
        ask.full = dialog.AddCheckbox("Export N/C/O bands", full_backbone)
        ask.only = dialog.AddCheckbox("Export selected only", selected_only)
        ask.restore_side = dialog.AddSlider("Restore worst sidechains %", restore_sidechain_percent, 0, 100, 0)
        ask.restore_side_bands = dialog.AddSlider(
            "Max bands per sidechain", restore_bands_per_sidechain, 1, MAX_BANDS_PER_SIDECHAIN, 0
        )
        ask.exclude = dialog.AddCheckbox("Don't band selected atoms", exclude_selected)
        ask.align = dialog.AddCheckbox("Restore: align to selected C-alpha", align_selected)
        dialog.AddLabel("Unchecked: automatic anchors with distance-outlier filtering.")
        ask.data = dialog.AddTextbox("Bands data:", serialized_text)
        ask.cancel = dialog.AddButton("Cancel", 0)
        ask.export = dialog.AddButton("Export / Recalc", 1)
        ask.restore = dialog.AddButton("Restore", -1)

        local action = dialog.Show(ask)
        ca_percent = clamp(round_int(ask.ca.value), 1, 100)
        sidechain_percent = clamp(round_int(ask.side.value), 0, 100)
        restore_sidechain_percent = clamp(round_int(ask.restore_side.value), 0, 100)
        restore_bands_per_sidechain = clamp(round_int(ask.restore_side_bands.value), 1, MAX_BANDS_PER_SIDECHAIN)
        full_backbone = ask.full.value and true or false
        exclude_selected = ask.exclude.value and true or false
        selected_only = ask.only.value and true or false
        align_selected = ask.align.value and true or false
        serialized_text = tostring(ask.data.value or "")

        if action == 1 then
            print("")
            print("=== BiS conformation export v" .. VERSION .. " ===")
            local payload, err, info = export_payload(
                ca_percent, sidechain_percent, full_backbone,
                exclude_selected, selected_only
            )
            if payload then
                serialized_text = payload
                printf("[EXPORT] done: eligible=%d C-alpha=%d backboneBands=%d sidechain=%d/%d " ..
                    "(available=%d, skipped=%d), total=%d",
                    info.eligible,
                    info.ca, info.backbone, info.sidechain, info.sidechain_requested,
                    info.sidechain_available, info.sidechain_skipped, info.records)
                print("Serialized data:\n" .. payload)
                print("Copy the Bands data field, open the target puzzle, run this script, and press Restore.")
            else
                print("[EXPORT] failed: " .. tostring(err))
            end
        elseif action == -1 then
            print("")
            print("=== BiS conformation restore v" .. VERSION .. " ===")
            local ok, err = restore_payload(
                serialized_text, align_selected, restore_sidechain_percent, restore_bands_per_sidechain,
                exclude_selected
            )
            if not ok then print("[RESTORE] failed: " .. tostring(err)) end
            break
        else
            break
        end
    end
end

print("BiS Conformation Transfer version " .. VERSION)
if require_api() then
    local ok, err = pcall(run_dialog)
    set_undo(true)
    if not ok then print("Script error: " .. tostring(err)) end
end
