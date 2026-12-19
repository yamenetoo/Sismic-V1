"""Minimum-event contiguous regionalization on a clipped metric grid.

Native heuristic implementations: adaptive quadtree, SKATER-style constrained
MST cuts, and multistart Max-P region growth. No optimality claim.
"""
from dataclasses import dataclass
from collections import deque
import heapq
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree

@dataclass
class Regionalization:
    method: str
    members: pd.DataFrame
    regions: object
    edges: list
    minimum_events: int
    unassigned_events: int
    unassigned_cells: int

def contiguous_edges(grid, tol=1e-6):
    """Actual rook contact: positive common-boundary length in metric CRS."""
    import shapely
    from .geo import grid_edges
    geoms=np.asarray(grid.geometry)
    loc={str(k):i for i,k in enumerate(grid.cell_id)}
    pairs=np.asarray([(loc[a],loc[b]) for a,b in grid_edges(grid)],int).reshape(-1,2)
    if not len(pairs): return pairs
    boundaries=shapely.boundary(geoms)
    # Chunk to limit memory on high-resolution coastal boundaries.
    kept=[]
    for block in np.array_split(pairs,max(1,int(np.ceil(len(pairs)/2000)))):
        contact=shapely.length(shapely.intersection(boundaries[block[:,0]],boundaries[block[:,1]]))
        kept.extend(block[contact>tol])
    return np.asarray(kept,int).reshape(-1,2)

def _matrix(n,edges,weights=None):
    if weights is None: weights=np.ones(len(edges))
    return csr_matrix((np.r_[weights,weights],(np.r_[edges[:,0],edges[:,1]],np.r_[edges[:,1],edges[:,0]])),shape=(n,n))

def _components(graph,nodes):
    if len(nodes)==0: return []
    k,lab=connected_components(graph[nodes][:,nodes],directed=False)
    return [nodes[lab==i] for i in range(k)]

def _quadtree(graph, nodes, ix,iy,counts,minimum):
    """Only split a parent square if every nonempty connected child meets threshold."""
    x0=int(ix[nodes].min()); y0=int(iy[nodes].min())
    width=max(int(ix[nodes].max())-x0+1,int(iy[nodes].max())-y0+1)
    side=1 << (width-1).bit_length()
    def recurse(ids,x,y,w):
        if w==1 or counts[ids].sum()<2*minimum: return [ids]
        half=w//2
        quadrant=(ix[ids]>=x+half).astype(int)+2*(iy[ids]>=y+half).astype(int)
        children=[]
        for q in range(4):
            for part in _components(graph,ids[quadrant==q]):
                if counts[part].sum()<minimum: return [ids]
                children.append((part,x+(q%2)*half,y+(q//2)*half))
        if not children: return [ids]
        out=[]
        for part,xx,yy in children: out.extend(recurse(part,xx,yy,half))
        return out
    # Search a small deterministic set of enclosing square origins to reduce
    # arbitrary alignment sensitivity. All choices use only supplied counts.
    xlo=int(ix[nodes].max())-side+1
    ylo=int(iy[nodes].max())-side+1
    xs=np.unique(np.rint(np.linspace(xlo,x0,5)).astype(int))
    ys=np.unique(np.rint(np.linspace(ylo,y0,5)).astype(int))
    best=None; best_score=None
    for x in xs:
        for y in ys:
            parts=recurse(nodes,int(x),int(y),side)
            spread=sum(float(len(a))*(float(np.var(ix[a]))+float(np.var(iy[a]))) for a in parts)
            score=(-len(parts),spread)
            if best_score is None or score<best_score: best,best_score=parts,score
    return best

def _tree_cut(tree,nodes,counts,features,area,minimum):
    """Best feasible cut of the induced MST by weighted SSE gain."""
    if counts[nodes].sum()<2*minimum: return None
    local=tree[nodes][:,nodes].tocsr()
    m=len(nodes); parent=np.full(m,-2,int); parent[0]=-1; order=[0]
    for v in order:
        nbr=local.indices[local.indptr[v]:local.indptr[v+1]]
        for x in nbr:
            if parent[x]==-2: parent[x]=v; order.append(x)
    if len(order)!=m: raise RuntimeError("tree piece is disconnected")
    c=counts[nodes].astype(float); a=area[nodes].copy()
    f=a[:,None]*features[nodes]
    for v in reversed(order[1:]):
        p=parent[v]; c[p]+=c[v]; a[p]+=a[v]; f[p]+=f[v]
    total=c[0]
    valid=np.flatnonzero((c>=minimum)&(total-c>=minimum)&(parent>=0))
    if not len(valid): return None
    w=a[valid]; other=a[0]-w
    diff=f[valid]/w[:,None]-(f[0]-f[valid])/other[:,None]
    gain=w*other/a[0]*np.sum(diff**2,axis=1)
    cut=int(valid[np.argmax(gain)]); p=int(parent[cut])
    keep=np.zeros(m,bool); keep[cut]=True; stack=[cut]
    for v in stack:
        nbr=local.indices[local.indptr[v]:local.indptr[v+1]]
        for x in nbr:
            if x!=p and not keep[x]: keep[x]=True; stack.append(x)
    return float(gain.max()),nodes[keep],nodes[~keep]

def _skater(graph,edges,nodes,counts,features,area,minimum):
    dif=np.linalg.norm(features[edges[:,0]]-features[edges[:,1]],axis=1)
    weighted=_matrix(graph.shape[0],edges,1e-6+dif)
    t=minimum_spanning_tree(weighted[nodes][:,nodes]); rr,cc=t.nonzero()
    tree=_matrix(graph.shape[0],np.column_stack([nodes[rr],nodes[cc]]))
    # Recursive best feasible MST cuts; each child is an induced tree component.
    out=[]; stack=[nodes]
    while stack:
        part=stack.pop(); cut=_tree_cut(tree,part,counts,features,area,minimum)
        if cut is None: out.append(part)
        else: stack.extend([cut[1],cut[2]])
    return out

def _grow_once(graph,nodes,counts,features,coords,minimum,rng):
    n=graph.shape[0]; labels=np.full(n,-1,int)
    remaining=nodes.copy(); region_count=0
    while len(remaining):
        parts=_components(graph,remaining)
        feasible=[a for a in parts if counts[a].sum()>=minimum]
        if not feasible: break
        # Larger remaining population first, random weighted occupied seed.
        part=max(feasible,key=lambda a:counts[a].sum())
        occupied=part[counts[part]>0]
        if not len(occupied): break
        seed=int(rng.choice(occupied,p=counts[occupied]/counts[occupied].sum()))
        available=np.zeros(n,bool); available[part]=True
        seen=set(); heap=[]
        def enqueue(v):
            if available[v] and labels[v]<0 and v not in seen:
                seen.add(v)
                d=np.linalg.norm(coords[v]-coords[seed])
                z=np.linalg.norm(features[v]-features[seed])
                heapq.heappush(heap,(float(d+1.5*z+rng.uniform(0,.1)),int(v)))
        enqueue(seed); picked=[]; total=0
        while heap and total<minimum:
            _,v=heapq.heappop(heap)
            picked.append(v); total+=counts[v]; labels[v]=region_count
            for u in graph.indices[graph.indptr[v]:graph.indptr[v+1]]: enqueue(int(u))
        if total<minimum: raise RuntimeError("feasible component exhausted unexpectedly")
        region_count+=1
        remaining=remaining[labels[remaining]<0]
    # Attach each residual cell by graph-distance multi-source BFS. Each
    # assignment has a parent already belonging to the same region.
    available=np.zeros(n,bool); available[nodes]=True
    q=deque(int(v) for v in nodes[labels[nodes]>=0])
    if not q: raise RuntimeError("no feasible region grown")
    while q:
        v=q.popleft()
        for u in graph.indices[graph.indptr[v]:graph.indptr[v+1]]:
            if available[u] and labels[u]<0:
                labels[u]=labels[v]; q.append(int(u))
    if np.any(labels[nodes]<0): raise RuntimeError("unassigned connected component")
    return [nodes[labels[nodes]==k] for k in range(region_count)]

def _score(parts,features,area,counts,minimum,graph):
    # Lexicographic preference: more regions, lower weighted within-region
    # dispersion, and fewer internal boundary edges (compactness proxy).
    labels=np.full(graph.shape[0],-1,int); sse=0.
    for i,part in enumerate(parts):
        labels[part]=i
        mean=np.average(features[part],axis=0,weights=area[part])
        sse+=np.sum(area[part]*np.sum((features[part]-mean)**2,axis=1))
    r,c=graph.nonzero(); mask=(labels[r]>=0)&(labels[c]>=0)&(labels[r]!=labels[c])
    return (-len(parts),float(sse)+float(mask.sum())*0.1)

def _maxp(graph,nodes,counts,features,coords,area,minimum,trials,seed):
    best=None; best_score=None; rng=np.random.default_rng(seed)
    upper=int(counts[nodes].sum()//minimum)
    for _ in range(trials):
        parts=_grow_once(graph,nodes,counts,features,coords,minimum,rng)
        score=_score(parts,features,area,counts,minimum,graph)
        if best_score is None or score<best_score: best,best_score=parts,score
    return best

def regionalize(grid,train_counts,*,method="maxp",minimum_events=50,trials=8,seed=42,edges=None):
    """Partition feasible connected components using integer training counts.

    train_counts: Series indexed by original cell_id (missing => zero).
    Every returned region is graph-contiguous and has >= minimum_events.
    Disconnected components with insufficient events remain unassigned.
    Adjacent clipped multipart atomic cells use cell-level rook connectivity.
    """
    import geopandas as gpd
    if method not in {"quadtree","skater","maxp"}: raise ValueError("unknown method")
    if int(minimum_events)!=minimum_events or minimum_events<1 or trials<1:
        raise ValueError("minimum_events and trials must be positive integers")
    grid=grid.reset_index(drop=True).copy(); n=len(grid)
    if not n or grid.cell_id.duplicated().any(): raise ValueError("nonempty unique grid required")
    s=pd.Series(train_counts); s.index=s.index.astype(str)
    if s.index.duplicated().any() or not set(s.index).issubset(set(grid.cell_id.astype(str))):
        raise ValueError("invalid training count IDs")
    counts=s.reindex(grid.cell_id.astype(str),fill_value=0).to_numpy(float)
    if not np.isfinite(counts).all() or np.any(counts<0) or np.any(counts!=np.floor(counts)): raise ValueError("invalid event counts")
    counts=counts.astype(int); area=grid.area_km2.to_numpy(float)
    if np.any(area<=0) or not np.isfinite(area).all(): raise ValueError("positive areas required")
    edges=contiguous_edges(grid) if edges is None else np.asarray(edges,int).reshape(-1,2)
    if np.any(edges<0) or np.any(edges>=n): raise ValueError("invalid graph edge")
    graph=_matrix(n,edges)
    coords=grid[["ix","iy"]].to_numpy(float)
    raw=np.column_stack([coords,np.log1p(counts/(area/np.median(area)))])
    features=(raw-raw.mean(axis=0))/np.maximum(raw.std(axis=0),1e-9)
    parts=[]
    for comp in _components(graph,np.arange(n)):
        if counts[comp].sum()<minimum_events: continue
        if method=="quadtree": sub=_quadtree(graph,comp,coords[:,0],coords[:,1],counts,minimum_events)
        elif method=="skater": sub=_skater(graph,edges,comp,counts,features,area,minimum_events)
        else: sub=_maxp(graph,comp,counts,features,coords,area,minimum_events,trials,seed)
        parts.extend(sub)
    labels=np.full(n,-1,int)
    for j,part in enumerate(parts):
        if np.any(labels[part]>=0) or counts[part].sum()<minimum_events or len(_components(graph,part))!=1:
            raise RuntimeError("invalid regionalization")
        labels[part]=j
    ids=[f"{method}_{k+1:03d}" for k in range(len(parts))]
    member=grid[["cell_id","ix","iy","area_km2"]].copy()
    member["region_id"]=[ids[j] if j>=0 else None for j in labels]
    member["n_events"]=counts
    if parts:
        geo=grid[["geometry","area_km2"]].copy()
        geo["region_id"]=member.region_id
        geo["n_events"]=counts; geo["n_cells"]=1
        regions=geo.dropna(subset=["region_id"]).dissolve(by="region_id",aggfunc={"area_km2":"sum","n_events":"sum","n_cells":"sum"}).reset_index()
        regions["compactness"]=4*np.pi*regions.geometry.area/regions.geometry.length**2
    else:
        regions=gpd.GeoDataFrame(columns=["region_id","area_km2","n_events","n_cells","compactness","geometry"],geometry="geometry",crs=grid.crs)
    region_edges=set()
    for a,b in edges:
        i,j=labels[a],labels[b]
        if i>=0 and j>=0 and i!=j: region_edges.add(tuple(sorted((ids[i],ids[j]))))
    return Regionalization(method,member,regions,sorted(region_edges),int(minimum_events),int(counts[labels<0].sum()),int(np.sum(labels<0)))

def merge_events(events,regionalization):
    """Reassign original raw events; extract records anew afterwards."""
    lookup=regionalization.members.set_index("cell_id").region_id
    out=events.copy(); out["base_cell_id"]=out.cell_id
    out["cell_id"]=out.cell_id.astype(str).map(lookup)
    return out.dropna(subset=["cell_id"]).reset_index(drop=True)
