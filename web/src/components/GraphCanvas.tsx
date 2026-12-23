import React, { useEffect, useRef, useState } from 'react';
import { Crosshair, Focus, Layers, Minus, Plus, ZoomIn } from 'lucide-react';
import type { ScopeGraphProjection } from '../engine/graphView';
import { canDrillInto, getDepthColor } from '../engine/graphView';
import type { GraphLayoutResult } from '../engine/layout';
import type { GhostPortNode, ViewEdge, XRayCircuit, XRayNode } from '../types/xray';

interface GraphCanvasProps {
  projection: ScopeGraphProjection;
  layout: GraphLayoutResult | null;
  layoutMode: 'constellation' | 'schematic';
  nodeMap: Map<string, XRayNode>;
  selectedNodeId: string | null;
  selectedEdgeId: string | null;
  hoveredNodeId: string | null;
  activeCircuit: XRayCircuit | null;
  isolateCircuit: boolean;
  rootStratum: 'files' | 'packages';
  highlightDominators: boolean;
  isRootScope: boolean;
  onSelectNode: (id: string) => void;
  onSelectEdge: (edge: ViewEdge) => void;
  onDrillNode: (id: string) => void;
  onJumpToGhost: (ghost: GhostPortNode) => void;
  onHoverNode: (id: string | null) => void;
  onChangeRootStratum: (stratum: 'files' | 'packages') => void;
  onToggleIsolateCircuit: () => void;
  onViewportChange: () => void;
  canvasContainerRef: React.RefObject<HTMLDivElement>;
}

export const GraphCanvas: React.FC<GraphCanvasProps> = ({
  projection,
  layout,
  layoutMode,
  nodeMap,
  selectedNodeId,
  selectedEdgeId,
  hoveredNodeId,
  activeCircuit,
  isolateCircuit,
  rootStratum,
  highlightDominators,
  isRootScope,
  onSelectNode,
  onSelectEdge,
  onDrillNode,
  onJumpToGhost,
  onHoverNode,
  onChangeRootStratum,
  onToggleIsolateCircuit,
  onViewportChange,
  canvasContainerRef,
}) => {
  const [transform, setTransform] = useState({ x: 0, y: 0, k: 1 });
  const [isPanning, setIsPanning] = useState(false);
  const panStart = useRef({ x: 0, y: 0, tx: 0, ty: 0 });
  const fittedKeyRef = useRef<string>('');

  const fitToView = () => {
    const container = canvasContainerRef.current;
    if (!container || !layout) return;
    const rect = container.getBoundingClientRect();
    if (rect.width < 20 || rect.height < 20) return;

    const padX = rect.width<500 ? 20 : 64;
    const padY = 84;
    const availW = Math.max(120, rect.width - padX * 2);
    const availH = Math.max(120, rect.height - padY * 2);
    const scale = Math.min(1.35, Math.max(0.08, Math.min(availW / layout.bounds.width, availH / layout.bounds.height)));

    const graphMidX = (layout.bounds.minX + layout.bounds.maxX) / 2;
    const graphMidY = (layout.bounds.minY + layout.bounds.maxY) / 2;
    const tx = rect.width / 2 - graphMidX * scale;
    const ty = rect.height / 2 - graphMidY * scale;
    setTransform({ x: tx, y: ty, k: scale });
  };

  // Auto-fit when scope, mode, or layout bounds change
  const layoutKey = layout
    ? `${projection.scopeNode.id}:${layoutMode}:${projection.isCircuitIsolated}:${projection.visibleNodes.length}:${layout.bounds.width.toFixed(0)}`
    : '';

  useEffect(() => {
    if (layout && layoutKey !== fittedKeyRef.current) {
      fittedKeyRef.current = layoutKey;
      fitToView();
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [layoutKey]);

  useEffect(()=>{
    const el=canvasContainerRef.current;
    if(!el)return;
    let prev=el.clientWidth;
    const obs=new ResizeObserver(()=>{if(prev!==el.clientWidth){prev=el.clientWidth;fitToView()}});
    obs.observe(el);return ()=>obs.disconnect();
  },[layoutKey]);
  // Notify Altium tether overlay on every pan/zoom frame
  useEffect(() => {
    onViewportChange();
  }, [transform, layout, onViewportChange]);

  const handleWheel: React.WheelEventHandler<SVGSVGElement> = (e) => {
    if(e.cancelable)e.preventDefault();
    const container = canvasContainerRef.current;
    if (!container) return;
    const rect = container.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const my = e.clientY - rect.top;
    const factor = e.deltaY < 0 ? 1.12 : 1 / 1.12;
    setTransform((prev) => {
      const nextK = Math.min(2.6, Math.max(0.08, prev.k * factor));
      const ratio = nextK / prev.k;
      return {
        k: nextK,
        x: mx - (mx - prev.x) * ratio,
        y: my - (my - prev.y) * ratio,
      };
    });
  };

  const handleMouseDown: React.MouseEventHandler<SVGSVGElement> = (e) => {
    if (e.button !== 0) return;
    setIsPanning(true);
    panStart.current = { x: e.clientX, y: e.clientY, tx: transform.x, ty: transform.y };
  };

  const handleMouseMove: React.MouseEventHandler<SVGSVGElement> = (e) => {
    if (!isPanning) return;
    const dx = e.clientX - panStart.current.x;
    const dy = e.clientY - panStart.current.y;
    setTransform((prev) => ({ ...prev, x: panStart.current.tx + dx, y: panStart.current.ty + dy }));
  };

  const endPan = () => setIsPanning(false);

  const zoomBy = (factor: number) => {
    const container = canvasContainerRef.current;
    if (!container) return;
    const rect = container.getBoundingClientRect();
    const cx = rect.width / 2;
    const cy = rect.height / 2;
    setTransform((prev) => {
      const nextK = Math.min(2.6, Math.max(0.08, prev.k * factor));
      const ratio = nextK / prev.k;
      return { k: nextK, x: cx - (cx - prev.x) * ratio, y: cy - (cy - prev.y) * ratio };
    });
  };

  // Compute ego-network neighborhood when hovering a node (Connected Papers style!)
  const focusId = hoveredNodeId;
  const focusNeighbors = new Set<string>();
  if (focusId) {
    focusNeighbors.add(focusId);
    for (const e of projection.edges) {
      if (e.source === focusId) focusNeighbors.add(e.target);
      if (e.target === focusId) focusNeighbors.add(e.source);
    }
  }

  const hasCircuit = Boolean(activeCircuit);
  const allGhostMap = new Map<string, GhostPortNode>();
  projection.ghostIn.forEach((g) => allGhostMap.set(g.id, g));
  projection.ghostOut.forEach((g) => allGhostMap.set(g.id, g));

  return (
    <div ref={canvasContainerRef} className="canvas-pane">
      {/* Top-Left Stratum / Scope Controls */}
      <div className="canvas-hud-top-left">
        <div className="stratum-pill">
          <Layers size={13} />
          {projection.isCircuitIsolated && activeCircuit ? (
            <>
              <span>
                Circuit Symbol View: <strong>{activeCircuit.name}</strong> ({projection.visibleNodes.length} bones)
              </span>
              <button
                id="exit-circuit-isolate-btn"
                type="button"
                className="seg-btn active"
                style={{ height: 22, padding: '0 8px', fontSize: 11 }}
                onClick={onToggleIsolateCircuit}
              >
                Back to Full Map
              </button>
            </>
          ) : (
            <>
              <span>
                Showing <strong>{projection.visibleNodes.length}</strong>{' '}
                {isRootScope ? (rootStratum === 'packages' ? 'packages' : 'files') : `children of ${projection.scopeNode.name}`}
              </span>
              {isRootScope && (
                <div className="segmented" style={{ padding: 1 }}>
                  <button
                    id="stratum-packages-btn"
                    type="button"
                    className={`seg-btn ${rootStratum === 'packages' ? 'active' : ''}`}
                    style={{ height: 21, padding: '0 7px', fontSize: 11 }}
                    onClick={() => onChangeRootStratum('packages')}
                  >
                    Packages
                  </button>
                  <button
                    id="stratum-files-btn"
                    type="button"
                    className={`seg-btn ${rootStratum === 'files' ? 'active' : ''}`}
                    style={{ height: 21, padding: '0 7px', fontSize: 11 }}
                    onClick={() => onChangeRootStratum('files')}
                  >
                    Files
                  </button>
                </div>
              )}
              {activeCircuit && (
                <button
                  id="isolate-circuit-btn"
                  type="button"
                  className="seg-btn"
                  style={{
                    height: 22,
                    padding: '0 8px',
                    fontSize: 11,
                    background: 'var(--signal-soft)',
                    color: 'var(--signal-deep)',
                    fontWeight: 600,
                  }}
                  onClick={onToggleIsolateCircuit}
                  title="Zoom into the exact function-by-function symbol graph of this circuit"
                >
                  <Focus size={12} />
                  Isolate {activeCircuit.nodeIds.length} Symbols
                </button>
              )}
            </>
          )}
        </div>
      </div>

      {/* Main Interactive SVG Canvas */}
      <svg
        className={`graph-svg ${isPanning ? 'panning' : ''}`}
        style={{touchAction:'none'}}
        onPointerDown={e=>{if(e.pointerType==='touch')handleMouseDown(e)}}
        onPointerMove={e=>{if(e.pointerType==='touch')handleMouseMove(e)}}
        onPointerUp={endPan}
        onPointerCancel={endPan}
        onWheel={handleWheel}
        onMouseDown={handleMouseDown}
        onMouseMove={handleMouseMove}
        onMouseUp={endPan}
        onMouseLeave={endPan}
      >
        <defs>
          <marker
            id="arrow-default"
            viewBox="0 0 10 10"
            refX="8"
            refY="5"
            markerWidth="5.5"
            markerHeight="5.5"
            orient="auto-start-reverse"
          >
            <path d="M 1 1.5 L 8.5 5 L 1 8.5 z" fill="#9da7ae" />
          </marker>
          <marker
            id="arrow-signal"
            viewBox="0 0 10 10"
            refX="8"
            refY="5"
            markerWidth="6"
            markerHeight="6"
            orient="auto-start-reverse"
          >
            <path d="M 1 1.5 L 8.5 5 L 1 8.5 z" fill="#1a9b4b" />
          </marker>
          <marker
            id="arrow-active"
            viewBox="0 0 10 10"
            refX="8"
            refY="5"
            markerWidth="6"
            markerHeight="6"
            orient="auto-start-reverse"
          >
            <path d="M 1 1.5 L 8.5 5 L 1 8.5 z" fill="#0e5862" />
          </marker>
        </defs>

        <g transform={`translate(${transform.x.toFixed(1)}, ${transform.y.toFixed(1)}) scale(${transform.k.toFixed(4)})`}>
          {/* Ghost Boundary Lane Headers when drilled in */}
          {layout && projection.ghostIn.length > 0 && (() => {
            const positions = projection.ghostIn
              .map((g) => layout.nodes.get(g.id))
              .filter((p): p is NonNullable<typeof p> => Boolean(p));
            if (positions.length === 0) return null;
            const minTopY = Math.min(...positions.map((p) => p.y - p.height / 2));
            const avgX = positions.reduce((s, p) => s + p.x, 0) / positions.length;
            return (
              <text
                x={avgX}
                y={minTopY - 14}
                textAnchor="middle"
                style={{
                  fontSize: 10,
                  fontWeight: 700,
                  letterSpacing: '0.07em',
                  fill: '#76808f',
                  textTransform: 'uppercase',
                }}
              >
                External Callers (In-Ports)
              </text>
            );
          })()}

          {layout && projection.ghostOut.length > 0 && (() => {
            const positions = projection.ghostOut
              .map((g) => layout.nodes.get(g.id))
              .filter((p): p is NonNullable<typeof p> => Boolean(p));
            if (positions.length === 0) return null;
            const minTopY = Math.min(...positions.map((p) => p.y - p.height / 2));
            const avgX = positions.reduce((s, p) => s + p.x, 0) / positions.length;
            return (
              <text
                x={avgX}
                y={minTopY - 14}
                textAnchor="middle"
                style={{
                  fontSize: 10,
                  fontWeight: 700,
                  letterSpacing: '0.07em',
                  fill: '#76808f',
                  textTransform: 'uppercase',
                }}
              >
                External Callees (Out-Ports)
              </text>
            );
          })()}

          {/* Edges Layer */}
          {layout &&
            projection.edges.map((edge) => {
              const routed = layout.edges.get(edge.id);
              if (!routed) return null;

              const isSelected = selectedEdgeId === edge.id;
              const isFocusEdge =
                Boolean(focusId) && (edge.source === focusId || edge.target === focusId);
              const isCircuit = edge.isCircuitEdge;

              const dimmed =
                (hasCircuit && !isCircuit && !isSelected) ||
                (Boolean(focusId) && !isFocusEdge && !isCircuit && !isSelected);

              const strokeW = Math.min(5.2, 1.3 + Math.log2(1 + edge.weight) * 1.05);
              const marker = isCircuit
                ? 'url(#arrow-signal)'
                : isSelected || isFocusEdge
                  ? 'url(#arrow-active)'
                  : 'url(#arrow-default)';

              return (
                <g key={edge.id}>
                  {/* Invisible wider hit target for easy joint clicking */}
                  <path
                    d={routed.path}
                    fill="none"
                    stroke="transparent"
                    strokeWidth={14}
                    style={{ cursor: 'pointer' }}
                    onClick={(ev) => {
                      ev.stopPropagation();
                      onSelectEdge(edge);
                    }}
                  />
                  <path
                    d={routed.path}
                    className={[
                      'edge-path',
                      edge.isGhostEdge ? 'ghost-edge' : '',
                      isCircuit ? 'circuit-edge' : '',
                      isSelected || isFocusEdge ? 'selected-edge' : '',
                      dimmed ? 'dimmed' : '',
                    ]
                      .filter(Boolean)
                      .join(' ')}
                    strokeWidth={isCircuit ? Math.max(2.4, strokeW) : strokeW}
                    strokeOpacity={isCircuit ? 0.95 : edge.isGhostEdge ? 0.55 : 0.65}
                    markerEnd={marker}
                    onClick={(ev) => {
                      ev.stopPropagation();
                      onSelectEdge(edge);
                    }}
                  />
                  {isCircuit && <path d={routed.path} className="edge-pulse" />}
                  {(isSelected || (edge.weight >= 3 && !dimmed && layoutMode === 'schematic')) && (
                    <g transform={`translate(${routed.midX.toFixed(1)}, ${routed.midY.toFixed(1)})`}>
                      <rect
                        x={-22}
                        y={-9}
                        width={44}
                        height={18}
                        rx={9}
                        fill="#ffffff"
                        stroke={isCircuit ? '#1a9b4b' : '#cfc9bc'}
                        strokeWidth={1}
                      />
                      <text
                        textAnchor="middle"
                        dy="3.5"
                        style={{
                          fontFamily: 'var(--font-mono)',
                          fontSize: 9.5,
                          fontWeight: 600,
                          fill: isCircuit ? '#127135' : '#495360',
                          pointerEvents: 'none',
                        }}
                      >
                        {edge.weight}×
                      </text>
                    </g>
                  )}
                </g>
              );
            })}

          {/* Ghost Boundary Port Nodes */}
          {layout &&
            [...projection.ghostIn, ...projection.ghostOut].map((ghost) => {
              const pos = layout.nodes.get(ghost.id);
              if (!pos) return null;
              return (
                <g
                  key={ghost.id}
                  className="ghost-node"
                  transform={`translate(${(pos.x - pos.width / 2).toFixed(1)}, ${(pos.y - pos.height / 2).toFixed(1)})`}
                  onClick={(ev) => {
                    ev.stopPropagation();
                    onJumpToGhost(ghost);
                  }}
                >
                  <title>External {ghost.side === 'in' ? 'Caller' : 'Callee'}: {ghost.node.qualifiedName} — Click to jump there</title>
                  <rect width={pos.width} height={pos.height} className="ghost-card" />
                  <circle
                    cx={ghost.side === 'in' ? pos.width : 0}
                    cy={pos.height / 2}
                    r={4}
                    fill="#ffffff"
                    stroke="#6b7a85"
                    strokeWidth={1.5}
                  />
                  <text
                    x={10}
                    y={16}
                    style={{
                      fontFamily: 'var(--font-mono)',
                      fontSize: 10.5,
                      fontWeight: 600,
                      fill: '#2c3844',
                      pointerEvents: 'none',
                    }}
                  >
                    {ghost.node.name.length > 18 ? ghost.node.name.slice(0, 17) + '…' : ghost.node.name}
                  </text>
                  <text
                    x={10}
                    y={29}
                    style={{
                      fontFamily: 'var(--font-sans)',
                      fontSize: 9.5,
                      fill: '#76808f',
                      pointerEvents: 'none',
                    }}
                  >
                    {ghost.side === 'in' ? 'caller' : 'callee'} · {ghost.weight} joint{ghost.weight > 1 ? 's' : ''}
                  </text>
                </g>
              );
            })}

          {/* Primary Visible Nodes Layer */}
          {layout &&
            projection.visibleNodes.map((node) => {
              const pos = layout.nodes.get(node.id);
              if (!pos) return null;

              const isSelected = selectedNodeId === node.id;
              const isHovered = hoveredNodeId === node.id;
              const stepNum = projection.circuitStepMap.get(node.id);
              const isCircuitNode = stepNum !== undefined;
              const isDominator =
                (highlightDominators && (node.isDominator || projection.circuitDominatorSet.has(node.id))) ||
                (hasCircuit && projection.circuitDominatorSet.has(node.id));
              const drillable = canDrillInto(node, nodeMap);

              const dimmed =
                (hasCircuit && !isCircuitNode && !isSelected) ||
                (Boolean(focusId) && !focusNeighbors.has(node.id) && !isCircuitNode && !isSelected);

              const fill = getDepthColor(node.metrics.depth);

              if (layoutMode === 'constellation') {
                const r = pos.radius;
                return (
                  <g
                    key={node.id}
                    data-xray-canvas-id={node.id}
                    className={[
                      'graph-node',
                      isSelected ? 'selected' : '',
                      isCircuitNode ? 'circuit-node' : '',
                      isDominator ? 'dominator-node' : '',
                      dimmed ? 'dimmed' : '',
                    ]
                      .filter(Boolean)
                      .join(' ')}
                    transform={`translate(${pos.x.toFixed(1)}, ${pos.y.toFixed(1)})`}
                    onClick={(ev) => {
                      ev.stopPropagation();
                      onSelectNode(node.id);
                    }}
                    onDoubleClick={(ev) => {
                      ev.stopPropagation();
                      if (drillable) onDrillNode(node.id);
                    }}
                    onMouseEnter={() => onHoverNode(node.id)}
                    onMouseLeave={() => onHoverNode(null)}
                  >
                    <title>
                      {node.qualifiedName} ({node.role}) · PageRank {(node.metrics.pagerank * 100).toFixed(0)}% · Fan-in {node.metrics.fanIn}
                      {drillable ? ' · Double-click to drill inside' : ''}
                    </title>

                    {/* Outer selection / dominator / circuit halo */}
                    {(isSelected || isCircuitNode || isDominator || isHovered) && (
                      <circle
                        r={r + 5.5}
                        fill="none"
                        stroke={
                          isCircuitNode
                            ? '#1a9b4b'
                            : isDominator
                              ? '#b86114'
                              : '#0e5862'
                        }
                        strokeWidth={isSelected ? 2.4 : 1.8}
                        strokeDasharray={isDominator && !isCircuitNode && !isSelected ? '4 2.5' : undefined}
                        opacity={0.9}
                      />
                    )}

                    {/* Main Connected-Papers circle */}
                    <circle
                      className="node-circle"
                      r={r}
                      fill={fill}
                      fillOpacity={0.92}
                      stroke="#ffffff"
                      strokeWidth={2}
                    />

                    {/* Inner subtle ring indicating drillable container (nested bones inside!) */}
                    {drillable && (
                      <circle
                        r={Math.max(6, r - 5)}
                        fill="none"
                        stroke="rgba(255,255,255,0.34)"
                        strokeWidth={1}
                        strokeDasharray="2.5 2.5"
                      />
                    )}

                    {/* Center micro-metric or step number */}
                    {stepNum !== undefined ? (
                      <g transform={`translate(${(r * 0.72).toFixed(1)}, ${(-r * 0.72).toFixed(1)})`}>
                        <circle r={10.5} fill="#1a9b4b" stroke="#ffffff" strokeWidth={1.8} />
                        <text
                          textAnchor="middle"
                          dy="3.6"
                          style={{
                            fontFamily: 'var(--font-mono)',
                            fontSize: 10.5,
                            fontWeight: 700,
                            fill: '#ffffff',
                            pointerEvents: 'none',
                          }}
                        >
                          {stepNum}
                        </text>
                      </g>
                    ) : (
                      drillable && (
                        <text
                          textAnchor="middle"
                          dy="3.5"
                          style={{
                            fontFamily: 'var(--font-mono)',
                            fontSize: 10,
                            fontWeight: 600,
                            fill: 'rgba(255,255,255,0.9)',
                            pointerEvents: 'none',
                          }}
                        >
                          {node.childrenIds.length}
                        </text>
                      )
                    )}

                    {/* Clean label underneath */}
                    <text className="node-label" y={r + 15} textAnchor="middle">
                      {node.name.length>21?node.name.slice(0,20)+'…':node.name}
                    </text>
                    <text className="node-sublabel" y={r + 27} textAnchor="middle">
                      {node.role === 'container' ? `${node.kind} · ${node.metrics.loc}L` : node.role}
                    </text>
                  </g>
                );
              }

              // Mode 2: Precision ELK Layered Schematic Module Card
              return (
                <g
                  key={node.id}
                  data-xray-canvas-id={node.id}
                  className={[
                    'graph-node',
                    isSelected ? 'selected' : '',
                    isCircuitNode ? 'circuit-node' : '',
                    isDominator ? 'dominator-node' : '',
                    dimmed ? 'dimmed' : '',
                  ]
                    .filter(Boolean)
                    .join(' ')}
                  transform={`translate(${(pos.x - pos.width / 2).toFixed(1)}, ${(pos.y - pos.height / 2).toFixed(1)})`}
                  onClick={(ev) => {
                    ev.stopPropagation();
                    onSelectNode(node.id);
                  }}
                  onDoubleClick={(ev) => {
                    ev.stopPropagation();
                    if (drillable) onDrillNode(node.id);
                  }}
                  onMouseEnter={() => onHoverNode(node.id)}
                  onMouseLeave={() => onHoverNode(null)}
                >
                  <title>
                    {node.qualifiedName} ({node.role}){drillable ? ' — Double-click to drill inside' : ''}
                  </title>
                  <rect width={pos.width} height={pos.height} className="schematic-card" />
                  {/* Left depth stripe */}
                  <rect x={0} y={0} width={5.5} height={pos.height} rx={2.5} fill={fill} />
                  {/* Input & Output schematic port pins */}
                  <circle cx={0} cy={pos.height / 2} r={3.5} fill="#ffffff" stroke={isCircuitNode ? '#1a9b4b' : '#8d99a3'} strokeWidth={1.5} />
                  <circle cx={pos.width} cy={pos.height / 2} r={3.5} fill="#ffffff" stroke={isCircuitNode ? '#1a9b4b' : '#8d99a3'} strokeWidth={1.5} />

                  {/* Module title & role */}
                  <text
                    x={14}
                    y={23}
                    style={{
                      fontFamily: 'var(--font-mono)',
                      fontSize: 11.5,
                      fontWeight: 600,
                      fill: '#15191f',
                      pointerEvents: 'none',
                    }}
                  >
                    {node.name.length > 22 ? node.name.slice(0, 21) + '…' : node.name}
                  </text>
                  <text
                    x={14}
                    y={41}
                    style={{
                      fontFamily: 'var(--font-sans)',
                      fontSize: 10,
                      fill: '#76808f',
                      pointerEvents: 'none',
                    }}
                  >
                    {node.role} · in:{node.metrics.fanIn} out:{node.metrics.fanOut}
                    {drillable ? ` · ${node.childrenIds.length}↓` : ''}
                  </text>

                  {/* Circuit Step Badge */}
                  {stepNum !== undefined && (
                    <g transform={`translate(${pos.width - 14}, 14)`}>
                      <circle r={10} fill="#1a9b4b" stroke="#ffffff" strokeWidth={1.6} />
                      <text
                        textAnchor="middle"
                        dy="3.4"
                        style={{
                          fontFamily: 'var(--font-mono)',
                          fontSize: 10,
                          fontWeight: 700,
                          fill: '#ffffff',
                          pointerEvents: 'none',
                        }}
                      >
                        {stepNum}
                      </text>
                    </g>
                  )}

                  {/* Dominator spine pip */}
                  {isDominator && stepNum === undefined && (
                    <rect
                      x={pos.width - 48}
                      y={8}
                      width={38}
                      height={15}
                      rx={3.5}
                      fill="#fdf2e5"
                      stroke="rgba(184,97,20,0.4)"
                    />
                  )}
                  {isDominator && stepNum === undefined && (
                    <text
                      x={pos.width - 29}
                      y={18.5}
                      textAnchor="middle"
                      style={{
                        fontFamily: 'var(--font-mono)',
                        fontSize: 8.5,
                        fontWeight: 700,
                        fill: '#b86114',
                        pointerEvents: 'none',
                      }}
                    >
                      SPINE
                    </text>
                  )}
                </g>
              );
            })}
        </g>
      </svg>

      {/* Bottom-Left Connected Papers Legend */}
      <div className="canvas-hud-bottom-left">
        <div className="hud-card legend-card">
          <div className="legend-title">
            <span>Architectural Depth</span>
            <span>{layoutMode === 'constellation' ? 'Size = Centrality' : 'ELK Orthogonal Flow'}</span>
          </div>
          <div className="depth-gradient-bar" />
          <div className="depth-gradient-labels">
            <span>Entry (0)</span>
            <span>Core</span>
            <span>Leaf / Sink</span>
          </div>
          <div className="legend-hints">
            <span className="legend-dot">
              <span className="legend-swatch" style={{ background: 'var(--signal)' }} />
              Circuit / Tether
            </span>
            <span className="legend-dot">
              <span className="legend-swatch" style={{ background: 'var(--dominator)' }} />
              Dominator Spine
            </span>
            <span className="legend-dot" style={{ color: 'var(--ink-muted)' }}>
              <ZoomIn size={11} /> Dbl-click to drill
            </span>
          </div>
        </div>
      </div>

      {/* Bottom-Right Zoom Controls */}
      <div className="canvas-hud-bottom-right">
        <div className="zoom-cluster">
          <button
            type="button"
            className="icon-btn"
            aria-label="Zoom out"
            title="Zoom out"
            onClick={() => zoomBy(1 / 1.2)}
          >
            <Minus size={14} />
          </button>
          <button
            type="button"
            className="icon-btn"
            aria-label="Fit graph to view"
            title="Fit graph to view"
            onClick={fitToView}
          >
            <Crosshair size={14} />
          </button>
          <button
            type="button"
            className="icon-btn"
            aria-label="Zoom in"
            title="Zoom in"
            onClick={() => zoomBy(1.2)}
          >
            <Plus size={14} />
          </button>
        </div>
      </div>
    </div>
  );
};
