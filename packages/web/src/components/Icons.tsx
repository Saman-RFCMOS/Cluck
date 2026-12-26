interface IconProps {
  size?: number;
  className?: string;
}

const base = (size: number, className?: string) => ({
  width: size,
  height: size,
  viewBox: "0 0 16 16",
  fill: "none",
  stroke: "currentColor",
  strokeWidth: 1.5,
  strokeLinecap: "round" as const,
  strokeLinejoin: "round" as const,
  className,
  "aria-hidden": true,
});

export function IconPlay({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <path d="M4.5 3.25v9.5l7.5-4.75-7.5-4.75Z" />
    </svg>
  );
}

export function IconStop({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <rect x="4" y="4" width="8" height="8" rx="1" />
    </svg>
  );
}

export function IconUpload({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <path d="M8 10.5V3.25M5.25 6 8 3.25 10.75 6M2.75 11.25v1.5a.75.75 0 0 0 .75.75h9a.75.75 0 0 0 .75-.75v-1.5" />
    </svg>
  );
}

export function IconDownload({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <path d="M8 2.75v7.25M5.25 7.25 8 10l2.75-2.75M2.75 11.25v1.5a.75.75 0 0 0 .75.75h9a.75.75 0 0 0 .75-.75v-1.5" />
    </svg>
  );
}

export function IconReset({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <path d="M3.25 6.5a5 5 0 1 1 .85 4.65M3.25 3.25v3.25h3.25" />
    </svg>
  );
}

export function IconSliders({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <path d="M2.5 4.5h6M11 4.5h2.5M9.75 3.25v2.5M2.5 8h2.5M7.5 8h6M6.25 6.75v2.5M2.5 11.5h7.5M12.5 11.5h1M11.25 10.25v2.5" />
    </svg>
  );
}

export function IconX({ size = 14, className }: IconProps) {
  return (
    <svg {...base(size, className)}>
      <path d="M4.25 4.25l7.5 7.5M11.75 4.25l-7.5 7.5" />
    </svg>
  );
}
