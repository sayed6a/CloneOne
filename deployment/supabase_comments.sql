-- Apply in a dedicated Supabase project. Keep the service-role key only in the
-- separate private admin deployment; the public app receives the anon key.
create table if not exists public.cloneone_comments (
  id uuid primary key default gen_random_uuid(),
  display_name text not null check (char_length(display_name) between 1 and 60),
  body text not null check (char_length(body) between 1 and 1200),
  status text not null default 'pending'
    check (status in ('pending', 'approved', 'hidden', 'deleted')),
  admin_reply text check (admin_reply is null or char_length(admin_reply) <= 1200),
  created_at timestamptz not null default now(),
  published_at timestamptz
);

create index if not exists cloneone_comments_publication_idx
  on public.cloneone_comments (status, published_at desc);
create index if not exists cloneone_comments_created_idx
  on public.cloneone_comments (created_at desc);

alter table public.cloneone_comments enable row level security;

drop policy if exists "public reads approved comments" on public.cloneone_comments;
create policy "public reads approved comments"
  on public.cloneone_comments
  for select
  to anon, authenticated
  using (status = 'approved');

drop policy if exists "public creates pending comments" on public.cloneone_comments;
create policy "public creates pending comments"
  on public.cloneone_comments
  for insert
  to anon, authenticated
  with check (status = 'pending' and admin_reply is null and published_at is null);

-- The browser may read only public fields and insert only the two submission
-- fields. It cannot approve, reply, update or delete.
revoke all on table public.cloneone_comments from anon, authenticated;
grant select (id, display_name, body, admin_reply, published_at)
  on public.cloneone_comments to anon, authenticated;
grant insert (display_name, body)
  on public.cloneone_comments to anon, authenticated;

-- Emergency global guards protect the free database from bursts and an
-- unbounded moderation queue. They complement the browser-session limiter;
-- production-scale distributed abuse control belongs at the deployment edge.
create or replace function public.cloneone_guard_comment_insert()
returns trigger
language plpgsql
security definer
set search_path = ''
as $$
begin
  if (
    select count(*) from public.cloneone_comments
    where created_at >= now() - interval '1 minute'
  ) >= 30 then
    raise exception 'Comment intake is temporarily busy';
  end if;
  if (
    select count(*) from public.cloneone_comments where status = 'pending'
  ) >= 1000 then
    raise exception 'Comment moderation queue is temporarily full';
  end if;
  new.status := 'pending';
  new.admin_reply := null;
  new.published_at := null;
  return new;
end;
$$;

revoke all on function public.cloneone_guard_comment_insert() from public;
drop trigger if exists cloneone_guard_comment_insert on public.cloneone_comments;
create trigger cloneone_guard_comment_insert
before insert on public.cloneone_comments
for each row execute function public.cloneone_guard_comment_insert();

-- The Supabase service-role key bypasses RLS and is reserved for moderation.
-- Never add a public UPDATE or DELETE policy.
