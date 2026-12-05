// The native SQL macro exports finite doubles and preserves each BIGINT ID as text.
function snapshotSource() {
    const encoded = document.getElementById("measurements").textContent.trim();
    const bytes = Uint8Array.from(atob(encoded), symbol => symbol.charCodeAt(0));
    const {names, rows} = JSON.parse(new TextDecoder().decode(bytes));
    const fields = names.map(name => ({name, lo:null, hi:null}));
    for (const row of rows) {
        row.vals.forEach((v, i) => {
            if (!Number.isFinite(v)) return;
            const f = fields[i];
            if (f.lo === null || v < f.lo) f.lo = v;
            if (f.hi === null || v > f.hi) f.hi = v;
        });
    }
    const schema = {fields, total: rows.length, hasSeries: rows.some(row => row.series !== null)};
    // Incremental centered sums avoid subtracting two large raw sums of squares.
    function regression(points, x, y) {
        let n=0, meanX=0, meanY=0, xx=0, xy=0, yy=0, lo=null, hi=null;
        for (const row of points) {
            const vx=row.vals[x], vy=row.vals[y];
            if (!row.matched || vx===null || vy===null) continue;
            const dx=vx-meanX, dy=vy-meanY;
            n++; meanX+=dx/n; meanY+=dy/n;
            xx+=dx*(vx-meanX); xy+=dx*(vy-meanY); yy+=dy*(vy-meanY);
            lo=lo===null ? vx : Math.min(lo,vx);
            hi=hi===null ? vx : Math.max(hi,vx);
        }
        const slope=n>1 && xx>0 ? xy/xx : null;
        return {x,y,n,lo,hi,slope,intercept:slope===null ? null : meanY-slope*meanX,
            r2:slope!==null && yy>0 ? (xy/Math.sqrt(xx)/Math.sqrt(yy))**2 : null};
    }
    return {
        schema: () => schema,
        query(indexes, filters, fits) {
            const points=rows.map(row=>({...row, matched:filters.every(([i,low,high])=>
                row.vals[i]!==null && row.vals[i]>=low && row.vals[i]<=high)}));
            return {rows:points.map(row=>({...row,vals:indexes.map(i=>row.vals[i])})),
                fits:fits.map(([x,y])=>regression(points,x,y))};
        }
    };
}
globalThis.miniplotSource=snapshotSource();
