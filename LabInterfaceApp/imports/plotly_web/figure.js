(() => {
  'use strict';
  const plot = document.getElementById('plot');
  const post = message => window.ipc.postMessage(JSON.stringify(message));
  const config = {responsive:true, scrollZoom:true, displaylogo:false, displayModeBar:true,
    modeBarButtonsToRemove:['toImage','lasso2d','select2d'], doubleClick:'reset'};
  let loading = false, again = false, revision = -1, original = null;
  // Plotly emits left clicks only. Preserve right-click removal of chirp points.
  plot.addEventListener('contextmenu', event => {
    event.preventDefault();
    if (!plot.data || !plot._fullLayout) return;
    const bounds = plot.getBoundingClientRect();
    for (const trace of plot.data) {
      if (trace.type !== 'heatmap') continue;
      const xa = plot._fullLayout['xaxis' + trace.xaxis.slice(1)];
      const ya = plot._fullLayout['yaxis' + trace.yaxis.slice(1)];
      const px = event.clientX-bounds.left-xa._offset, py = event.clientY-bounds.top-ya._offset;
      if (px < 0 || px > xa._length || py < 0 || py > ya._length) continue;
      const nearest = (axis, values, position) => values.reduce((best, value, index) =>
        value !== null && Math.abs(axis.d2p(value)-position) < Math.abs(axis.d2p(values[best])-position) ? index : best, 0);
      const ix = nearest(xa, trace.x, px), iy = nearest(ya, trace.y, py);
      post({action:'click', revision, button:3, axis:trace.meta.axis,
        x:trace.meta.raw_x[ix], y:trace.meta.raw_y[iy]});
      break;
    }
  });
  const fail = error => {
    const box = document.getElementById('error');
    box.hidden = false;
    box.textContent = 'Graph could not load. Please report this directly to the application owner.';
    post({action:'error', message:String(error.message || error)});
  };
  function axes() {
    return Object.keys(plot.layout).filter(key => /^xaxis\d*$/.test(key)).map(key => {
      const suffix = key.slice(5), ykey = 'yaxis' + suffix;
      return {axis:suffix ? Number(suffix)-1 : 0,
        x:plot._fullLayout[key].range, y:plot._fullLayout[ykey].range};
    });
  }
  async function reload() {
    if (loading) {again = true; return;}
    loading = true;
    try {
      const response = await fetch(`${window.plotlyFigureId}.json?time=${Date.now()}`, {cache:'no-store'});
      if (!response.ok) throw new Error('Graph data could not be read (' + response.status + ').');
      const figure = await response.json();
      figure.data.forEach(trace => {
        if (trace.type === 'heatmap' && trace.meta.raw_x) {
          trace.customdata = trace.meta.raw_y.map(y => trace.meta.raw_x.map(x => [x,y]));
        }
      });
      // Plotly mutates its layout during zoom/pan. Keep Reset's source separate.
      original = JSON.parse(JSON.stringify(figure.layout));
      await Plotly.react(plot, figure.data, figure.layout, config);
      revision = figure.revision;
      plot.removeAllListeners('plotly_click');
      plot.removeAllListeners('plotly_relayout');
      plot.removeAllListeners('plotly_restyle');
      plot.on('plotly_click', event => {
        const point=event.points[0], value=point.customdata;
        if (Array.isArray(value)) post({action:'click', revision, axis:point.data.meta.axis, x:value[0], y:value[1]});
      });
      plot.on('plotly_relayout', () => post({action:'view', revision, axes:axes()}));
      plot.on('plotly_restyle', () => post({action:'visibility', revision, traces:plot.data.map(trace => ({
        axis:trace.meta.axis, line:trace.meta.line, visible:trace.visible !== false && trace.visible !== 'legendonly'
      }))}));
      document.getElementById('error').hidden = true;
      post({action:'ready', revision, traces:plot.data.length});
    } catch (error) {fail(error);}
    finally {loading = false; if(again) {again=false;reload();}}
  }
  window.plotlyCanvas = {
    reload,
    reset:() => {
      const update = {};
      if (!original) return;
      Object.keys(original).filter(key => /^([xy])axis\d*$/.test(key)).forEach(key => {
        update[key+'.range'] = original[key].range;
        update[key+'.autorange'] = false;
      });
      Plotly.relayout(plot, update).catch(fail);
    },
    capture:async token => {
      try {
        const image = await Plotly.toImage(plot, {format:'png', width:plot.clientWidth, height:plot.clientHeight, scale:2});
        post({action:'png', token, image});
      } catch (error) {fail(error);}
    }
  };
  window.addEventListener('resize', () => {if(plot.data) Plotly.Plots.resize(plot);});
  window.addEventListener('unhandledrejection', event => fail(event.reason));
  window.addEventListener('error', event => fail(event.error || event.message));
  reload();
})();
