import os as _os

def _parse_newick(s):
    s = s.strip()
    if s.endswith(";"):
        s = s[:-1]
    children, name, blen = {}, {}, {}
    cnt = 0
    stack = []
    i = 0
    n = len(s)
    while i < n:
        c = s[i]
        if c == "(":
            node = cnt
            cnt += 1
            children[node] = []
            if stack:
                children[stack[-1]].append(node)
            stack.append(node)
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            node = stack.pop()
            i += 1
            j = i
            while j < n and s[j] not in ",():":
                j += 1
            i = j
            if i < n and s[i] == ":":
                j = i + 1
                while j < n and s[j] not in ",()":
                    j += 1
                blen[node] = float(s[i + 1:j])
                i = j
        else:
            j = i
            while j < n and s[j] not in ",():":
                j += 1
            nm = s[i:j]
            i = j
            node = cnt
            cnt += 1
            children[node] = []
            name[node] = nm
            children[stack[-1]].append(node)
            if i < n and s[i] == ":":
                j = i + 1
                while j < n and s[j] not in ",()":
                    j += 1
                blen[node] = float(s[i + 1:j])
                i = j
    return children, name, blen


def _rooted_tree(path, root_mode):
    children, name, blen = _parse_newick(open(path).read())
    adj = {k: [] for k in children}
    for p, kids in children.items():
        for k in kids:
            L = blen.get(k, 0.0)
            adj[p].append([k, L])
            adj[k].append([p, L])
    tips = {nm: k for k, nm in name.items()}

    def far(src):
        dist = {src: 0.0}
        prev = {src: None}
        st = [src]
        while st:
            x = st.pop()
            for y, L in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + L
                    prev[y] = x
                    st.append(y)
        best = max(tips.values(), key=lambda t: dist[t])
        return best, dist, prev

    if root_mode == "midpoint":
        a = next(iter(tips.values()))
        u, _, _ = far(a)
        v, dist, prev = far(u)
        D = dist[v]
        path = [v]
        while prev[path[-1]] is not None:
            path.append(prev[path[-1]])
        path.reverse()
        half = D / 2.0
        x, y, off = path[0], path[1], 0.0
        for k in range(len(path) - 1):
            x, y = path[k], path[k + 1]
            L = dist[y] - dist[x]
            if dist[x] + L >= half:
                off = half - dist[x]
                break
    else:
        t = tips[root_mode]
        x, y = t, adj[t][0][0]
        L = adj[t][0][1]
        off = L / 2.0
    L = None
    for e in adj[x]:
        if e[0] == y:
            L = e[1]
    r = max(adj) + 1
    adj[x] = [e for e in adj[x] if e[0] != y]
    adj[y] = [e for e in adj[y] if e[0] != x]
    adj[r] = [[x, off], [y, L - off]]
    adj[x].append([r, off])
    adj[y].append([r, L - off])
    parent = {r: None}
    kids = {k: [] for k in adj}
    order = []
    st = [r]
    while st:
        z = st.pop()
        order.append(z)
        for w, _L in adj[z]:
            if w != parent[z]:
                parent[w] = z
                kids[z].append(w)
                st.append(w)
    return r, parent, kids, order, tips


def site_groups(path, presence, known, root_mode="midpoint"):
    root, parent, kids, order, tips = _rooted_tree(path, root_mode)
    post = order[::-1]
    out = {}
    total = 0
    lost = 0
    rootgain = 0
    for site, carry in presence.items():
        mask = {}
        for t_name, t in tips.items():
            if t_name in carry:
                mask[t] = 2
            elif t_name in known:
                mask[t] = 1
            else:
                mask[t] = 3
        for z in post:
            if kids[z]:
                inter = 3
                union = 0
                for k in kids[z]:
                    inter &= mask[k]
                    union |= mask[k]
                mask[z] = inter if inter else union
        state = {}
        for z in order:
            m = mask[z]
            if parent[z] is None:
                state[z] = 1 if (m & 1) else 2
            else:
                ps = state[parent[z]]
                state[z] = ps if (m & ps) else (1 if (m & 1) else 2)
        gains = 0
        if state[root] == 2:
            gains += 1
            rootgain += 1
        for z in order:
            if parent[z] is not None and state[z] == 2 and state[parent[z]] == 1:
                gains += 1
            if parent[z] is not None and state[z] == 1 and state[parent[z]] == 2:
                lost += 1
        total += gains
        for t_name in carry:
            if t_name not in tips:
                continue
            z = tips[t_name]
            while parent[z] is not None and state[parent[z]] == 2:
                z = parent[z]
            out[(site, t_name)] = ("T", z)
    return out, total, lost, rootgain
