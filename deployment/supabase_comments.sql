-- Run once in a new Supabase project. Keep the service-role key only in the
-- separate admin deployment; the public CloneOne deployment receives the anon key.
create table if not exists public.cloneone_comments (
  id uuid primary key default gen_random_uuid(),
  display_name text not null check (char_length(display_name) between 1 and 60),
  body text not null check (char_length(body) between 1 and 1200),
  status text not null default 'pending' check (status in ('pending', 'approved', 'hidden', 'deleted')),
  admin_reply text check (admin_reply is null or char_length(admin_reply) <= 1200),
  created_at timestamptz not null default now(),
  published_at timestamptz
);
alter table public.cloneone_comments enable row level security;
create policy "public reads approved comments" on public.cloneone_comments for select using (status = 'approved');
create policy "public creates pending comments" on public.cloneone_comments for insert with check (status = 'pending' and admin_reply is null and published_at is null);

-- Use a server-side admin client with the service-role key for moderation.
-- Do not grant public UPDATE or DELETE policies.
